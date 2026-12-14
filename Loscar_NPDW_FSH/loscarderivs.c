/****************************************************************
  LOSCAR Model: Long-term Ocean-atmosphere-Sediment
                CArbon cycle Reservoir Model

  When using LOSCAR, cite as:

  Zeebe, R. E., Zachos, J. C., and Dickens, G. R. Carbon dioxide
  forcing alone insufficient to explain Paleocene-Eocene Thermal
  Maximum warming. Nature Geoscience, doi:10.1038/NGEO578 (2009)

  Richard E. Zeebe
  School of Ocean and Earth
  Science and Technology
  Department of Oceanography
  University of Hawaii at Manoa
  1000 Pope Road, MSB 504
  Honolulu, HI 96822, USA
  email: loscar.model@gmail.com
****************************************************************/
#include <math.h>
#include <stdlib.h>
#include "defs.h"
#include "utils.h"

#include "common.h"

int fconv1;
int fconv2;
double t_trans_start;
double t_trans_end;

const int WEATHERABILITY_EVOLUTION_ENABLED = 0;
const double KW_START_VALUE = 1; 
const double KW_END_VALUE = 0.95;     
const double KW_EVOLUTION_DURATION = 1e6;

const int WEATHERING_EVOLUTION_ENABLED = 0;
const double nsi_START_VALUE = 0.2; 
const double nsi_END_VALUE = 0.4;     
const double nsi_EVOLUTION_DURATION = 1e6;

const int FSH_TRANSITION_ENABLED = 0;
const double FSH_END_VALUE = 4.275;
const double FSH_TRANSITION_DURATION = 1.0e6;
const double CONVEYOR_TRANSITION_DEGREE = 1.0;

const int BIO_PUMP_TEMP_FEEDBACK = 0; 
extern double rrain; 
extern double frei;  

const double SENS_RRAIN = 0.04;
const double SENS_FREI  = 0.035;

double g_dyn_rrain;
double g_dyn_frei;

static double g_rrain_ref = -999.0;
static double g_frei_ref  = -999.0;
static int g_bio_initialized = 0;   

const int POLAR_AMPLIFICATION = 0;

const int DYNAMIC_OCEAN_ENABLED = 0; 
static double g_dyn_thc_stepped = -1.0; 
static double g_dyn_tso_stepped = -1.0;
static double g_dyn_tto_stepped = -1.0;
static double g_dyn_mxv_stepped[NB+1];
static double g_dyn_mhd_stepped[NB+1];
static double g_last_update_time = -9999.0;
extern double thc, tso, tto; 
extern double *mxv, *mhd;      
extern double dxsav;           
double g_model_time = 0.0;

static double g_ref_T_L = -999.0; 
static double g_ref_T_H = -999.0; 
static double g_ref_T_I = -999.0; 

int g_dyn_state_initialized = 0; 

void calculate_dynamic_factors_for_step(
    double t, double* T_ocean, 
    double* out_scaling_factor_thc, 
    double* out_scaling_factor_mxv  
) {
    double T_current_L_avg; 
    double T_current_H;     
    double T_current_I;     

#ifdef FTYS 
    T_current_L_avg = (T_ocean[1] + T_ocean[2] + T_ocean[3] + T_ocean[11]) / 4.0;
    T_current_H = T_ocean[10];
    T_current_I = (T_ocean[4] + T_ocean[5] + T_ocean[6] + T_ocean[12]) / 4.0; 
#else 
    T_current_L_avg = (T_ocean[1] + T_ocean[2] + T_ocean[3]) / 3.0;
    T_current_H = T_ocean[10];
    T_current_I = (T_ocean[4] + T_ocean[5] + T_ocean[6]) / 3.0;
#endif
 
    if (!g_dyn_state_initialized) {
        g_ref_T_L = T_current_L_avg;
        g_ref_T_H = T_current_H;
        g_ref_T_I = T_current_I;
        
        g_rrain_ref = rrain;
        g_frei_ref  = frei;
        
        g_dyn_rrain = g_rrain_ref;
        g_dyn_frei  = g_frei_ref;
        
        g_dyn_state_initialized = 1; 
        g_bio_initialized = 1;       
        
        printf("\n=== Dynamic Baseline Initialized at t=%.2f ===\n", t);
        printf("Ref Temps -> Low: %.2f, High: %.2f, Interm: %.2f\n", 
               g_ref_T_L, g_ref_T_H, g_ref_T_I);
        printf("Bio Refs  -> rrain: %.2f, frei: %.2f\n", g_rrain_ref, g_frei_ref);
    }
    
    double delta_T_ref_global = g_ref_T_L - g_ref_T_H;
    double delta_T_current_global = T_current_L_avg - T_current_H; 
    
    const double THC_SENSITIVITY = 2.0;
    double gradient_ratio = 1.0;
    
    if (delta_T_ref_global < 0.1) delta_T_ref_global = 0.1; 

    gradient_ratio = delta_T_current_global / delta_T_ref_global;

    *out_scaling_factor_thc = 1.0 + (gradient_ratio - 1.0) * THC_SENSITIVITY;
    
    if (*out_scaling_factor_thc > 1.5) *out_scaling_factor_thc = 1.5;
    if (*out_scaling_factor_thc < 0.2) *out_scaling_factor_thc = 0.2; 

    for (int k = 1; k <= 3; k++) {
        const double MXV_MAX_FACTOR = 1.5; 
        const double MXV_MIN_FACTOR = 0.5; 
        const double MXV_SENSITIVITY = 0.15; 

        double delta_T_current_vertical = T_ocean[k] - T_ocean[k+3];
        
        double delta_T_ref_vertical = g_ref_T_L - g_ref_T_I;

        double normalized_delta_T = (delta_T_current_vertical - delta_T_ref_vertical) * MXV_SENSITIVITY;
        double tanh_factor = tanh(normalized_delta_T);
        
        double center_point = (MXV_MAX_FACTOR + MXV_MIN_FACTOR) / 2.0; 
        double amplitude = (MXV_MAX_FACTOR - MXV_MIN_FACTOR) / 2.0;    

        out_scaling_factor_mxv[k] = center_point - tanh_factor * amplitude;
    }    

    if (BIO_PUMP_TEMP_FEEDBACK) {
        double delta_T_cooling = g_ref_T_L - T_current_L_avg;
        
        g_dyn_rrain = g_rrain_ref + (delta_T_cooling * SENS_RRAIN);
        
        if (g_dyn_rrain < 4.0)  g_dyn_rrain = 4.0;
        if (g_dyn_rrain > 15.0) g_dyn_rrain = 15.0;

        g_dyn_frei = g_frei_ref - (delta_T_cooling * SENS_FREI);

        if (g_dyn_frei < 0.2) g_dyn_frei = 0.2; 
        if (g_dyn_frei > 0.95) g_dyn_frei = 0.95;
        
    } else {
        g_dyn_rrain = g_rrain_ref; 
        g_dyn_frei  = g_frei_ref;  
    }
}

void derivs(double t,double *y, double *yp)
{

extern double g_dyn_rrain, g_dyn_frei, g_dyn_thc_scale, g_dyn_mxv_scale[];
 
 int k,kk;	
 double *dic,*alk,*po4,*tcb,*dox,*dicc,*dicp,*alkp,*po4p,
	    *tcbp,*doxp,*diccp;
 double *co2,*pco2,*co3,*hpls,*ph,*kh,*o2sat;
 double *alpdb,*alpdg,*alpcb,alpu,alpcorg;
 double *eplv,*ealv,*enlv,*pplv,*eclv,*exlv,eah,pph,enh,ech,exh,
	    oi,gtha,gthi,sdn,pco2a,catmp,*kasv0,*kasv,fvc,fsi,finc,
        fvccc,fsicc,fincc,fkrgcc,*fkrgccb,d13cems,remscc,
	    *vask0,*vask,*fmmo,fems=0,femscc,tmp;
 double *eplvcc,*ealvcc,*eclvcc,*exlvcc,ephcc,eahcc,echcc,exhcc,
	    *rccb,pcco2a,ccatmp;
	    
 char mssg[BUFSIZ];	
#ifdef FSED
 int i,j,fc0flag=0,fcc0flag=0,fc1flag=0,*kda,*kdi,*kdp,*lea,*lei,*lep,
	 *jja,*jji,*jjp,ns1,ns2,jsh=2;
 double *fcva,*fcvi,*fcvp,*fcvap,*fcvip,*fcvpp,
	    *frrfa,*frrfi,*frrfp,eaa,eai,eap,fpra,fpri,fprp,
	    *fprva,*fprvi,*fprvp,*tsedv,*ssedv,kspcsed,**co3satm,
        *omva,*omvi,*omvp,ffphi,*phia,*phii,*phip,
        *rscva,*rscvi,*rscvp,*rsrva,*rsrvi,*rsrvp,
	    *rsva,*rsvi,*rsvp,*dka,*dki,*dkp,*dissa,*dissi,*dissp,
	    *rdva,*rdvi,*rdvp,*wva,*wvi,*wvp,*wcva,*wcvi,*wcvp,
	    *fba,*fbi,*fbp,*gsda,*gsdi,*gsdp,**dissm,bbf,rcak,
        *fdr,*fshva,*fshvi,*fshvp,tmpa,tmpi,tmpp;
  #ifdef FTYS
  int *kdt,*lett,*jjt;
  double *fcvt,*fcvtp,*frrft,eatt,fprt,*fprvt,*omvt,*phit,
	     *rscvt,*rsrvt,*rsvt,*dkt,*disst,*rdvt,*wvt,*wcvt,
	     *fbt,*gsdt,fsht,*fshvt,tmpt;
  #endif
  #ifdef FSEDCC
  double *fccva,*fccvi,*fccvp,*fccvap,*fccvip,*fccvpp,
	     eaacc,eaicc,eapcc,*fpracc,*fpricc,*fprpcc,
	     *rccsa,*rccsi,*rccsp,*rscvacc,*rscvicc,*rscvpcc,
         *rdvacc,*rdvicc,*rdvpcc,*wcvacc,*wcvicc,*wcvpcc,
         **dissmcc,*gga,*ggi,*ggp,*hha,*hhi,*hhp;
   #ifdef FTYS
   double *fccvt,*fccvtp,eatcc,*fprtcc,*rccst,*rscvtcc,
	      *rdvtcc,*wcvtcc,*ggt,*hht;
   #endif 
 #endif	 
#endif	

int m1[4+1]={0,1,2,3,11};
 int m2[4+1]={0,1,2,3, 9};
 int m3[4+1]={0,1,2,3, 7};

 if(t < 0.0) ferrwrt("derivs(): time is negative");

for(k=1;k<=NEQ;k++)
    yp[k]    =  0.0; 

 if(ffflag == 1){
      fems = finterp(t,tems,yems,ltem,0);
	 fems *= 1.e15/12.;  
   d13cems = -25.0;     
    remscc = (d13cems/1.e3+1.)*RST;
    femscc = remscc*fems;
 }

dic   = dvector(1,NB);
 alk   = dvector(1,NB);
 po4   = dvector(1,NB);
 tcb   = dvector(1,NB);
 dox   = dvector(1,NB);
 dicc  = dvector(1,NB);
 dicp  = dvector(1,NB);
 alkp  = dvector(1,NB);
 po4p  = dvector(1,NB);
 tcbp  = dvector(1,NB);
 doxp  = dvector(1,NB);
 diccp = dvector(1,NB);
 rccb  = dvector(1,NB);

 for(k=1;k<=NB;k++){
    dic[k] = y[k];
    alk[k] = y[k+1*NB];
    po4[k] = y[k+2*NB]*MMTOM; 
    
   dicp[k] = 0.0;
   alkp[k] = 0.0;
   po4p[k] = 0.0;
 }

if(po4[10] < 0.0){
   fprintf(stderr,"\nHighLat PO4 = %e mol/m3",po4[10]);
   fwarn("derivs(): HighLat PO4 is negative. Increase initial PO4?");
 }

for(k=1;k<=NLS;k++){	
  if(po4[k] < 0.0){
    fprintf(stderr,"\nLowLat PO4[%d] = %e mol/m3",k,po4[k]);
    ferrwrt("derivs(): LowLat PO4 is negative. Reduce FBIOL?");
  }
 }	

if(NOCT >= 4){
 for(k=1;k<=NB;k++){
    tcb[k] = y[k+3*NB]*TSCAL; 
   tcbp[k] = 0.0;
 }	 
} else {
 for(k=1;k<=NB;k++)
    tcb[k] = tcb0[k];         
 }

if(NOCT >= 5){
 
 for(k=1;k<=NB;k++){
    dox[k] = y[k+4*NB];       
   doxp[k] = 0.0;
 }	 
 
 for(k=1;k<=NB;k++){	
  if(dox[k] < 0.0){
    fprintf(stderr,"\nDissolved Oxygen: dox[%d] = %e mol/m3",k,dox[k]);
    fwarn("derivs(): Diss. O2 is negative (<anoxic). Reduce CBIOH?");
  }
 }
}

if(NOCT >= 6){
 
 for(k=1;k<=NB;k++){          
    dicc[k] = y[k+5*NB]*CNTI; 
   diccp[k] = 0.0;
    rccb[k] = dicc[k]/dic[k]; 
 }
}

if(NCATM == 1){	
 	
 pco2a = y[NOCT*NB+1]/PPMTOMMSQ/CNTI; 
 catmp = 0.0;             
}	

if(NCCATM == 1){	
 	
 pcco2a = y[NOCT*NB+2]/PPMTOMMSQ;    
 ccatmp = 0.0;            
}	

#ifdef FSED
 fcva  = dvector(1,NSD);
 fcvi  = dvector(1,NSD);
 fcvp  = dvector(1,NSD);
 fcvap = dvector(1,NSD);
 fcvip = dvector(1,NSD);
 fcvpp = dvector(1,NSD);
 #ifdef FTYS
 fcvt  = dvector(1,NSD);
 fcvtp = dvector(1,NSD); 
 #endif

for(k=1;k<=NSD;k++){
    fcva[k] = y[NOATM+k];
    fcvi[k] = y[NOATM+k+1*NSD];
    fcvp[k] = y[NOATM+k+2*NSD];
    #ifdef FTYS
    fcvt[k] = y[NOATM+k+3*NSD];
    #endif	 
    
   fcvap[k] = 0.0;
   fcvip[k] = 0.0;
   fcvpp[k] = 0.0;
   #ifdef FTYS
   fcvtp[k] = 0.0;
   #endif	 
 } 

#ifdef FSEDCC
 fccva  = dvector(1,NSD);
 fccvi  = dvector(1,NSD);
 fccvp  = dvector(1,NSD);
 fccvap = dvector(1,NSD);
 fccvip = dvector(1,NSD);
 fccvpp = dvector(1,NSD);
 #ifdef FTYS
 fccvt  = dvector(1,NSD);
 fccvtp = dvector(1,NSD);
 #endif

for(k=1;k<=NSD;k++){
    fccva[k] = y[NOATM+k+(3+KTY)*NSD]*CNTI; 
    fccvi[k] = y[NOATM+k+(4+KTY)*NSD]*CNTI; 
    fccvp[k] = y[NOATM+k+(5+KTY)*NSD]*CNTI; 
    #ifdef FTYS
    fccvt[k] = y[NOATM+k+(6+KTY)*NSD]*CNTI; 
    #endif	 
    
    fccvap[k] = 0.0;
    fccvip[k] = 0.0;
    fccvpp[k] = 0.0;
    #ifdef FTYS
    fccvtp[k] = 0.0;
    #endif	 
 } 
#endif 

for(k=1;k<=NSD;k++){
    if(fcva[k] < 0.0 || fcvi[k] < 0.0 || fcvp[k] < 0.0){
		fc0flag = 1;
		break;
	}
    #ifdef FTYS
    if(fcvt[k] < 0.0){
		fc0flag = 1;
		break;
	}
    #endif
#ifdef FSEDCC
    if(fccva[k] < 0.0 || fccvi[k] < 0.0 || fccvp[k] < 0.0){
		fcc0flag = 1;
		break;
	}
#endif
 }
 if(fc0flag == 1){
	printf("\n\n@ at t=%e\n",t);
	ferrwrt("derivs(): fc < 0.0. Reduce EPSLV? Raise FCSML?");
 }
 if(fcc0flag == 1){
	printf("\n\n@ at t=%e\n",t);
	ferrwrt("derivs(): fcc < 0.0. Reduce EPSLV? Raise FCSML?");
 }

for(k=1;k<=NSD;k++){
    if(fcva[k] > 1.0 || fcvi[k] > 1.0 || fcvp[k] > 1.0)
		 fc1flag = 1;
 }
 if(fc1flag == 1){
    sprintf(mssg,"derivs(): fc > 1 at t=%.2e. Check final fc values.",t);
    fwarn(mssg);	 
 }

ns1 = nlid[1];
 ns2 = nlid[1]+nlid[2];
#endif 

eplv  = dvector(1,NLS);
 ealv  = dvector(1,NLS);
 enlv  = dvector(1,NLS);
 pplv  = dvector(1,NLS);
 eclv  = dvector(1,NLS);
 exlv  = dvector(1,NLS);
 co2   = dvector(1,NB);
 pco2  = dvector(1,NB); 
 co3   = dvector(1,NB);
 hpls  = dvector(1,NB);
 ph    = dvector(1,NB);
 kh    = dvector(1,NB);
 o2sat = dvector(1,NB);
 kasv0 = dvector(1,NB);
 kasv  = dvector(1,NB);
 vask0 = dvector(1,NB);
 vask  = dvector(1,NB);
 fmmo  = dvector(1,NB);
 alpdb = dvector(1,NB);
 alpdg = dvector(1,NB);
 alpcb = dvector(1,NB);
 eplvcc = dvector(1,NLS);
 ealvcc = dvector(1,NLS);
 eclvcc = dvector(1,NLS);
 exlvcc = dvector(1,NLS);
 fkrgccb = dvector(1,NB);
#ifdef FSED
  
 fprva = dvector(1,NSD);
 fprvi = dvector(1,NSD);
 fprvp = dvector(1,NSD);
 frrfa = dvector(1,NSD);
 frrfi = dvector(1,NSD);
 frrfp = dvector(1,NSD);

 tsedv = dvector(1,NSD);
 ssedv = dvector(1,NSD);

 co3satm = dmatrix(1,NOC,1,NSD);

 omva  = dvector(1,NSD);
 omvi  = dvector(1,NSD);
 omvp  = dvector(1,NSD);

 kda   = ivector(1,NSD);
 kdi   = ivector(1,NSD);
 kdp   = ivector(1,NSD);

 phia  = dvector(1,NSD);
 phii  = dvector(1,NSD);
 phip  = dvector(1,NSD);

 rscva = dvector(1,NSD);
 rscvi = dvector(1,NSD);
 rscvp = dvector(1,NSD);

 rsrva = dvector(1,NSD);
 rsrvi = dvector(1,NSD);
 rsrvp = dvector(1,NSD);

 rsva  = dvector(1,NSD);
 rsvi  = dvector(1,NSD);
 rsvp  = dvector(1,NSD);

 dka   = dvector(1,NSD);
 dki   = dvector(1,NSD);
 dkp   = dvector(1,NSD);

 dissa = dvector(1,NSD);
 dissi = dvector(1,NSD);
 dissp = dvector(1,NSD);

 rdva  = dvector(1,NSD);
 rdvi  = dvector(1,NSD);
 rdvp  = dvector(1,NSD);

 wva   = dvector(1,NSD);
 wvi   = dvector(1,NSD);
 wvp   = dvector(1,NSD);

 lea   = ivector(1,NSD);
 lei   = ivector(1,NSD);
 lep   = ivector(1,NSD);

 wcva  = dvector(1,NSD);
 wcvi  = dvector(1,NSD);
 wcvp  = dvector(1,NSD);

 fba   = dvector(1,NSD);
 fbi   = dvector(1,NSD);
 fbp   = dvector(1,NSD);

 gsda  = dvector(1,NSD);
 gsdi  = dvector(1,NSD);
 gsdp  = dvector(1,NSD);

 jja   = ivector(1,NSD);
 jji   = ivector(1,NSD);
 jjp   = ivector(1,NSD);

 fdr   = dvector(1,NOC);
 fshva = dvector(1,NSD);
 fshvi = dvector(1,NSD);
 fshvp = dvector(1,NSD);
 #ifdef FTYS
  fprvt = dvector(1,NSD);
  frrft = dvector(1,NSD);
  omvt  = dvector(1,NSD);
  kdt   = ivector(1,NSD);
  phit  = dvector(1,NSD);
  rscvt = dvector(1,NSD);
  rsrvt = dvector(1,NSD);
  rsvt  = dvector(1,NSD);
  dkt   = dvector(1,NSD);
  disst = dvector(1,NSD);
  rdvt  = dvector(1,NSD);
  wvt   = dvector(1,NSD);
  lett  = ivector(1,NSD);
  wcvt  = dvector(1,NSD);
  fbt   = dvector(1,NSD);
  gsdt  = dvector(1,NSD);
  jjt   = ivector(1,NSD);
  fshvt = dvector(1,NSD);
 #endif

 dissm = dmatrix(1,NOC,1,NSD);
 #ifdef FSEDCC
 rccsa   = dvector(1,NSD);
 rccsi   = dvector(1,NSD);
 rccsp   = dvector(1,NSD);

 fpracc  = dvector(1,NSD);
 fpricc  = dvector(1,NSD);
 fprpcc  = dvector(1,NSD);

 rscvacc = dvector(1,NSD);
 rscvicc = dvector(1,NSD);
 rscvpcc = dvector(1,NSD);

 rdvacc  = dvector(1,NSD);
 rdvicc  = dvector(1,NSD);
 rdvpcc  = dvector(1,NSD);

 wcvacc  = dvector(1,NSD);
 wcvicc  = dvector(1,NSD);
 wcvpcc  = dvector(1,NSD);

 gga      = dvector(1,NSD);
 ggi      = dvector(1,NSD);
 ggp      = dvector(1,NSD);

 hha      = dvector(1,NSD);
 hhi      = dvector(1,NSD);
 hhp      = dvector(1,NSD);

 #ifdef FTYS
  rccst   = dvector(1,NSD);
  fprtcc  = dvector(1,NSD);
  rscvtcc = dvector(1,NSD);
  rdvtcc  = dvector(1,NSD);
  wcvtcc  = dvector(1,NSD);
  ggt     = dvector(1,NSD);
  hht     = dvector(1,NSD);
 #endif 
 dissmcc = dmatrix(1,NOC,1,NSD);
 #endif 
#endif 

static double g_next_print_time_log = 0.0;
const int TOTAL_LOG_STEPS = 10;
extern double tfinal;

if (DYNAMIC_OCEAN_ENABLED) {

    if (t >= g_last_update_time + dxsav || g_dyn_thc_stepped < 0.0) {
        
        double scaling_factor_thc = 1.0;
        double scaling_factor_mxv[NB+1]; 
        for(int i=0; i<=NB; i++) scaling_factor_mxv[i] = 1.0;
        
        calculate_dynamic_factors_for_step(t, tcb, &scaling_factor_thc, scaling_factor_mxv);

        g_dyn_thc_stepped = thc * scaling_factor_thc;
        g_dyn_tso_stepped = tso * scaling_factor_thc;
        g_dyn_tto_stepped = tto * scaling_factor_thc;
        
        for (int k = 1; k <= NB; k++) {
            if (mhd) g_dyn_mhd_stepped[k] = mhd[k] * scaling_factor_thc;
            
            if (mxv) {
                if (k >= 1 && k <= 3) { 
                    g_dyn_mxv_stepped[k] = mxv[k] * scaling_factor_mxv[k];
                } 
#ifdef FTYS
                else if (k == 4 || k == 11) { 
                     g_dyn_mxv_stepped[k] = mxv[k] * scaling_factor_thc; 
                }
#endif
                else { 
                    g_dyn_mxv_stepped[k] = mxv[k] * scaling_factor_thc;
                }
            }
        }
        
        g_last_update_time = t; 

        double total_duration = (tfinal > 0) ? tfinal : 1.0e6; 
        
        if (g_next_print_time_log == 0.0 && t == 0.0) {
             g_next_print_time_log = dxsav; 
        }

        if (t >= g_next_print_time_log || t == 0.0) {
            
            if (t < dxsav * 2.0) {
                fprintf(stderr, "\n%-10s %-8s %-8s %-8s %-8s %-8s %-8s\n", 
                       "Time(kyr)", "THC(Sv)", "MXV_A", "MXV_P", "R_rain", "Frei", "dT_Cool");
                fprintf(stderr, "------------------------------------------------------------------\n");
            }

            double current_T_L;
            #ifdef FTYS
                current_T_L = (tcb[1]+tcb[2]+tcb[3]+tcb[11]) / 4.0;
            #else
                current_T_L = (tcb[1]+tcb[2]+tcb[3]) / 3.0;
            #endif
            
            double dt_cool_val = (g_dyn_state_initialized) ? (g_ref_T_L - current_T_L) : 0.0;

            fprintf(stderr, "%-10.1f %-8.2f %-8.2f %-8.2f %-8.2f %-8.3f %-8.2f\n", 
            	t/ 1000.0,                          
                g_dyn_thc_stepped / YTOSEC / 1e6,    
                g_dyn_mxv_stepped[1] / YTOSEC / 1e6, 
                g_dyn_mxv_stepped[3] / YTOSEC / 1e6, 
                g_dyn_rrain,                         
                g_dyn_frei,                          
                dt_cool_val              
            );

            g_next_print_time_log += (total_duration / (double)TOTAL_LOG_STEPS);
        }
    }

} else {
    if (g_dyn_thc_stepped < 0.0) {
        g_dyn_thc_stepped = thc;
        g_dyn_tso_stepped = tso;
        g_dyn_tto_stepped = tto;
        for (int k = 1; k <= NB; k++) {
            if (mhd) g_dyn_mhd_stepped[k] = mhd[k];
            if (mxv) g_dyn_mxv_stepped[k] = mxv[k];
        }
        g_dyn_rrain = rrain;
        g_dyn_frei  = frei;
        
        fprintf(stderr, "INFO: Dynamic ocean module DISABLED. Using static params.\n");
    }
}

for(k=1;k<=NB;k++){
   fcsys(&co2[k],&pco2[k],&co3[k],&hpls[k],&ph[k],&kh[k],&o2sat[k],
         dic[k]/RHO,alk[k]/RHO,hgssv[k],tcb[k],salv[k],prsv[k],
         cac,mgc,s4c);
   hgssv[k] = hpls[k];
 }

fsetv(kasv0,0.0,NB);        
 for(k=1;k<=NTS;k++)
   kasv0[kkv[k]] = 0.06;     
 vvelm(kasv,kasv0,ab,NB);    

fsetv(vask0,0.0,NB);       
 for(k=1;k<=NTS;k++)        
   vask0[kkv[k]] = 3.*365.; 
 vvelm(vask,vask0,ab,NB);   

falpha(alpdb,alpdg,alpcb,&alpu,tcb,kkv,NTS);

for(k=1;k<=NLS;k++)
    eplv[k] = fepl*mxv[k]*po4[kiv[k]]/REDPC; 

vsclr(ealv,2./rrain,eplv,NLS);  
 vsclr(pplv,REDPC   ,eplv,NLS);  
 vsclr(enlv,REDNC   ,eplv,NLS);  

for(k=1;k<=NLS;k++)
    eclv[k] = eplv[k]+0.5*ealv[k];

eah =       0.0;    
 pph = eph*REDPC;    
 enh = eph*REDNC;    
 
 ech = eph+0.5*eah;

if(NOCT >= 6){	
 
 alpcorg = epscorg/1.e3+1.;
 for(k=1;k<=3;k++){
    eplvcc[k] = alpcorg*rccb[k]*eplv[k];
    ealvcc[k] =         rccb[k]*ealv[k];
    eclvcc[k] = eplvcc[k]+0.5*ealvcc[k];
 }
 ephcc = alpcorg*rccb[10]*eph;
 eahcc =         rccb[10]*eah;
 echcc = ephcc+0.5*eahcc;
 #ifdef FTYS
 k = 4;
 eplvcc[k] = alpcorg*rccb[11]*eplv[k];
 ealvcc[k] =         rccb[11]*ealv[k];
 eclvcc[k] =  eplvcc[k]+0.5*ealvcc[k];
 #endif
}

#ifdef MMPO4H

 if(po4[10] < PMMK){
   pph *= PMMV*po4[10]/(PMM0+po4[10]);
   if(po4[10] < 0.0)
		 pph = 0.0;
 }
#endif

if(NOCT >= 5){	

 for(k=1;k<=NB;k++){
    fmmo[k] = dox[k]/(dox[k]+KMMOX); 
	if(dox[k] < 0.0)
		 fmmo[k] = 0.0;
 }
}

oi = 1.-g_dyn_frei;

#ifdef FSED
 
 eaa   = ealv[1]+eah*gp[7]; 
 eai   = ealv[2]+eah*gp[8];
 eap   = ealv[3]+eah*gp[9];

fpra  = (1.-nuwd)*eaa*.5/ab[1]; 
 fpri  = (1.-nuwd)*eai*.5/ab[2]; 
 fprp  = (1.-nuwd)*eap*.5/ab[3]; 

fsetv(fprva,fpra,NSD);          
 fsetv(fprvi,fpri,NSD);          
 fsetv(fprvp,fprp,NSD);          

fsetv(frrfa,frrf*1.0,NSD);
 fsetv(frrfi,frrf*1.0,NSD);
 fsetv(frrfp,frrf*0.5,NSD); 

 #ifdef FTYS 
  eatt  = ealv[4];
  fprt  = (1.-nuwd)*eatt*.5/ab[11];
  fsetv(fprvt,fprt,NSD);     
  fsetv(frrft,frrf*6.0,NSD); 
 #endif

 #ifdef FSEDCC
 
 vdelm(rccsa,fccva,fcva,NSD);    
 vdelm(rccsi,fccvi,fcvi,NSD);    
 vdelm(rccsp,fccvp,fcvp,NSD);    
 eaacc  = ealvcc[1]+eahcc*gp[7]; 
 eaicc  = ealvcc[2]+eahcc*gp[8]; 
 eapcc  = ealvcc[3]+eahcc*gp[9];  
 fsetv(fpracc,(1.-nuwd)*eaacc*.5/ab[1],NSD); 
 fsetv(fpricc,(1.-nuwd)*eaicc*.5/ab[2],NSD); 
 fsetv(fprpcc,(1.-nuwd)*eapcc*.5/ab[3],NSD); 
  #ifdef FTYS 
   vdelm(rccst,fccvt,fcvt,NSD);
   eatcc  = ealvcc[4]; 
   fsetv(fprtcc,(1.-nuwd)*eatcc*.5/ab[11],NSD);
  #endif 
 #endif 

double fsh_step;
 if(FSH_TRANSITION_ENABLED && t < FSH_TRANSITION_DURATION) {
   const double FSH_START_VALUE = fsh;
   double transition_fraction = t / FSH_TRANSITION_DURATION;
   fsh_step = FSH_START_VALUE + (FSH_END_VALUE - FSH_START_VALUE) * transition_fraction;
   }else{
   fsh_step = FSH_END_VALUE; 
   }
 
 fdr[1] = (1.-fsh_step*vsumlh(asva,NSD,    1,jsh))/
                  vsumlh(asva,NSD,jsh+1,NSD);
 fdr[2] = (1.-fsh_step*vsumlh(asvi,NSD,    1,jsh))/
                  vsumlh(asvi,NSD,jsh+1,NSD);
 fdr[3] = (1.-fsh_step*vsumlh(asvp,NSD,    1,jsh))/
                  vsumlh(asvp,NSD,jsh+1,NSD);
 #ifdef FTYS 
 #define FSHTX (0.99*1./vsumlh(asvt,NSD,1,jsh))
  fsht = pow(fsh_step,nsht);
  if(fsht > FSHTX) fsht = FSHTX;
  fdr[4] = (1.-fsht*vsumlh(asvt,NSD,    1,jsh))/
                    vsumlh(asvt,NSD,jsh+1,NSD);
 #endif
 
 for(j=1;j<=jsh;j++){
	 fshva[j] = fsh_step;
	 fshvi[j] = fsh_step;
	 fshvp[j] = fsh_step;
     #ifdef FTYS 
	 fshvt[j] = fsht;
     #endif	 
 }

for(j=jsh+1;j<=NSD;j++){
	 fshva[j] = fdr[1];
	 fshvi[j] = fdr[2];
	 fshvp[j] = fdr[3];
     #ifdef FTYS 
	 fshvt[j] = fdr[4];
     #endif	 
 }
 
 vvelm(fprva,fshva,fprva,NSD);
 vvelm(fprvi,fshvi,fprvi,NSD);
 vvelm(fprvp,fshvp,fprvp,NSD);
 
 vvelm(frrfa,fshva,frrfa,NSD);
 vvelm(frrfi,fshvi,frrfi,NSD);
 vvelm(frrfp,fshvp,frrfp,NSD);
 #ifdef FTYS 
 vvelm(fprvt,fshvt,fprvt,NSD);
 vvelm(frrft,fshvt,frrft,NSD);
 #endif
 #ifdef FSEDCC
 
 vvelm(fpracc,fshva,fpracc,NSD);
 vvelm(fpricc,fshvi,fpricc,NSD);
 vvelm(fprpcc,fshvp,fprpcc,NSD);
 #ifdef FTYS 
 vvelm(fprtcc,fshvt,fprtcc,NSD);
 #endif
 #endif

for(i=1;i<=3;i++){ 
  for(k=1;k<=NSD;k++){ 
     tsedv[k] =  tcb[klid[k]+i-1];
     ssedv[k] = salv[klid[k]+i-1];
     kspfun(&kspcsed,&tmp,tsedv[k],ssedv[k],0.1*dsv[k],cac,mgc,s4c);
	 co3satm[i][k] = kspcsed/cac;  
  }
 }
#ifdef FTYS 
  for(k=1;k<=NSD;k++){ 
     tsedv[k] =  tcb[klidt[k]];
     ssedv[k] = salv[klidt[k]];
     kspfun(&kspcsed,&tmp,tsedv[k],ssedv[k],0.1*dsv[k],cac,mgc,s4c);
	 co3satm[4][k] = kspcsed/cac;  
  }
#endif

for(k=1;k<=NSD;k++){
     omva[k] = co3[klid[k]]  /co3satm[1][k]; 
     omvi[k] = co3[klid[k]+1]/co3satm[2][k]; 
     omvp[k] = co3[klid[k]+2]/co3satm[3][k];
     #ifdef FTYS 
     omvt[k] = co3[klidt[k]] /co3satm[4][k];
     #endif	 
 }
 dfind(kda,omva,NSD,LARGEQ,1.0,MZOM);
 dfind(kdi,omvi,NSD,LARGEQ,1.0,MZOM);
 dfind(kdp,omvp,NSD,LARGEQ,1.0,MZOM);
 #ifdef FTYS 
 dfind(kdt,omvt,NSD,LARGEQ,1.0,MZOM);
 #endif	 

ffphi = (phi1-phi0)/(1.-phi1);
 for(k=1;k<=NSD;k++){
     phia[k] = (phi0+ffphi*fcva[k])/(1.+ffphi*fcva[k]);
     phii[k] = (phi0+ffphi*fcvi[k])/(1.+ffphi*fcvi[k]);
     phip[k] = (phi0+ffphi*fcvp[k])/(1.+ffphi*fcvp[k]);
     #ifdef FTYS 
     phit[k] = (phi0+ffphi*fcvt[k])/(1.+ffphi*fcvt[k]);
     #endif	 
 }

vsclr(rscva,MTOKGCACR/RHOS/(1.-phi1),fprva,NSD);
 vsclr(rscvi,MTOKGCACR/RHOS/(1.-phi1),fprvi,NSD);
 vsclr(rscvp,MTOKGCACR/RHOS/(1.-phi1),fprvp,NSD);
 
 vsclr(rsrva,1./RHOS/(1.-phi0),frrfa,NSD);
 vsclr(rsrvi,1./RHOS/(1.-phi0),frrfi,NSD);
 vsclr(rsrvp,1./RHOS/(1.-phi0),frrfp,NSD);
 
 vvsum(rsva,rscva,rsrva,NSD);
 vvsum(rsvi,rscvi,rsrvi,NSD);
 vvsum(rsvp,rscvp,rsrvp,NSD);

 #ifdef FTYS 
 vsclr(rscvt,MTOKGCACR/RHOS/(1.-phi1),fprvt,NSD);
 vsclr(rsrvt,1./RHOS/(1.-phi0),frrft,NSD);
 vvsum(rsvt,rscvt,rsrvt,NSD);
 #endif	 

 #ifdef FSEDCC

vsclr(rscvacc,MTOKGCACR/RHOS/(1.-phi1),fpracc,NSD); 
 vsclr(rscvicc,MTOKGCACR/RHOS/(1.-phi1),fpricc,NSD); 
 vsclr(rscvpcc,MTOKGCACR/RHOS/(1.-phi1),fprpcc,NSD); 
 #ifdef FTYS 
 vsclr(rscvtcc,MTOKGCACR/RHOS/(1.-phi1),fprtcc,NSD); 
 #endif	 
 #endif

fsetv(dissa,0.0,NSD);
 fsetv(dissi,0.0,NSD);
 fsetv(dissp,0.0,NSD);
 #ifdef FTYS 
 fsetv(disst,0.0,NSD);
 #endif	 

#ifdef KCORR18
 rcak = (cac/CAM)*(1./rksp);
#else
 rcak = (cac/CAM)*(1./(1.-ALPKC*(MGM/CAM-mgc/cac)));
#endif

for(k=1;k<=NSD;k++){
   if(kda[k] == 0){
      dka[k] = kssd*pow((co3satm[1][k]-co3[klid[k]]  )*rcak,ncsd);
    dissa[k] = sqrt(fcva[k])*dka[k];
   }
   if(kdi[k] == 0){
      dki[k] = kssd*pow((co3satm[2][k]-co3[klid[k]+1])*rcak,ncsd);
	dissi[k] = sqrt(fcvi[k])*dki[k];
   }
   if(kdp[k] == 0){
      dkp[k] = kssd*pow((co3satm[3][k]-co3[klid[k]+2])*rcak,ncsd);
	dissp[k] = sqrt(fcvp[k])*dkp[k];
   }
   #ifdef FTYS 
   if(kdt[k] == 0){
      dkt[k] = kssd*pow((co3satm[4][k]-co3[klidt[k] ])*rcak,ncsd);
	disst[k] = sqrt(fcvt[k])*dkt[k];
   }
   #endif	 
 }

dfind(jja,fcva,NSD,SMALLER,fcsml,fcsml);
 dfind(jji,fcvi,NSD,SMALLER,fcsml,fcsml);
 dfind(jjp,fcvp,NSD,SMALLER,fcsml,fcsml);
 #ifdef FTYS 
 dfind(jjt,fcvt,NSD,SMALLER,fcsml,fcsml);
 #endif

 bbf = sqrt(1./fcsml);          
 for(k=1;k<=NSD;k++){
   if(kda[k] == 0 && jja[k] != 0)
     dissa[k] = fcva[k]*dka[k]*bbf; 
   if(kdi[k] == 0 && jji[k] != 0)
     dissi[k] = fcvi[k]*dki[k]*bbf; 
   if(kdp[k] == 0 && jjp[k] != 0)
     dissp[k] = fcvp[k]*dkp[k]*bbf; 
   #ifdef FTYS 
   if(kdt[k] == 0 && jjt[k] != 0)
     disst[k] = fcvt[k]*dkt[k]*bbf; 
   #endif
 }

vsclr(rdva,MTOKGCACR/RHOS/(1.-phi1),dissa,NSD); 
 vsclr(rdvi,MTOKGCACR/RHOS/(1.-phi1),dissi,NSD); 
 vsclr(rdvp,MTOKGCACR/RHOS/(1.-phi1),dissp,NSD); 

vvsub(wva,rsva,rdva,NSD); 
 vvsub(wvi,rsvi,rdvi,NSD); 
 vvsub(wvp,rsvp,rdvp,NSD); 

dfind(lea,wva,NSD,SMALLER,0.0,MZER);
 dfind(lei,wvi,NSD,SMALLER,0.0,MZER);
 dfind(lep,wvp,NSD,SMALLER,0.0,MZER);

 #ifdef FTYS 
 vsclr(rdvt,MTOKGCACR/RHOS/(1.-phi1),disst,NSD);
 vvsub(wvt,rsvt,rdvt,NSD); 
 dfind(lett,wvt,NSD,SMALLER,0.0,MZER);
 #endif

for(k=1;k<=NSD;k++){
     wcva[k] = fcva[k]*wva[k]*(1.-phia[k])/(1.-phi1);
     wcvi[k] = fcvi[k]*wvi[k]*(1.-phii[k])/(1.-phi1);
     wcvp[k] = fcvp[k]*wvp[k]*(1.-phip[k])/(1.-phi1);
	 #ifdef FTYS 
     wcvt[k] = fcvt[k]*wvt[k]*(1.-phit[k])/(1.-phi1);
     #endif
 }
 
 fsetv(fba,1.0,NSD);
 fsetv(fbi,1.0,NSD);
 fsetv(fbp,1.0,NSD);
 #ifdef FTYS 
 fsetv(fbt,1.0,NSD);
 #endif

#ifdef FSEDCC

vvelm(wcvacc,rccsa,wcva,NSD);
 vvelm(wcvicc,rccsi,wcvi,NSD);
 vvelm(wcvpcc,rccsp,wcvp,NSD);
 #ifdef FTYS 
 vvelm(wcvtcc,rccst,wcvt,NSD);
 #endif 
#endif

#define NEWERSN
#ifdef NEWERSN
 for(k=1;k<=NSD;k++){
   if(lea[k] != 0){
     wcva[k]  = fc0a[k]*wva[k]*(1.-phiia[k])/(1.-phi1);
      fba[k]  = 1.0;
    #ifdef FSEDCC
    wcvacc[k] = wcva[k]*fcc0a[k]/fc0a[k];
    #endif
   }
   if(lei[k] != 0){
     wcvi[k]  = fc0i[k]*wvi[k]*(1.-phiii[k])/(1.-phi1);
      fbi[k]  = 1.0;	   
    #ifdef FSEDCC
    wcvicc[k] = wcvi[k]*fcc0i[k]/fc0i[k];
    #endif
   }
   if(lep[k] != 0){
     wcvp[k]  = fc0p[k]*wvp[k]*(1.-phiip[k])/(1.-phi1);
      fbp[k]  = 1.0;	   
    #ifdef FSEDCC
    wcvpcc[k] = wcvp[k]*fcc0p[k]/fc0p[k];
    #endif
   }
   #ifdef FTYS 
   if(lett[k] != 0){
     wcvt[k]  = fc0t[k]*wvt[k]*(1.-phiit[k])/(1.-phi1);
      fbt[k]  = 1.0;	   
    #ifdef FSEDCC
    wcvtcc[k] = wcvt[k]*fcc0t[k]/fc0t[k];
    #endif
   }
   #endif 
 }
#else 

for(k=1;k<=NSD;k++){
   if(lea[k] != 0){
     wcva[k]  = -(1.-fc0a[k])*wva[k]*(1.-phiia[k])/(1.-phi0);
     wcva[k] +=  rsrva[k];
      fba[k]  = 0.0;	   
   }
   if(lei[k] != 0){
     wcvi[k]  = -(1.-fc0i[k])*wvi[k]*(1.-phiii[k])/(1.-phi0);
     wcvi[k] +=  rsrvi[k];
      fbi[k]  = 0.0;	   
   }
   if(lep[k] != 0){
     wcvp[k]  = -(1.-fc0p[k])*wvp[k]*(1.-phiip[k])/(1.-phi0);
     wcvp[k] +=  rsrvp[k];
      fbp[k]  = 0.0;	   
   }
   #ifdef FTYS 
   if(lett[k] != 0){
     wcvt[k]  = -(1.-fc0t[k])*wvt[k]*(1.-phiit[k])/(1.-phi0);
     wcvt[k] +=  rsrvt[k];
      fbt[k]  = 0.0;	   
   }
   #endif 
 } 
 vvelm(wcvacc,rccsa,wcva,NSD);
 vvelm(wcvicc,rccsi,wcvi,NSD);
 vvelm(wcvpcc,rccsp,wcvp,NSD);
 #ifdef FTYS 
 vvelm(wcvtcc,rccst,wcvt,NSD);
 #endif 
#endif

for(k=1;k<=NSD;k++){
     tmpa = ffphi*(1.-phi0)/(1.+ffphi*fcva[k])/(1.+ffphi*fcva[k]);
  gsda[k] =   hsl*(1.-phia[k]-fcva[k]*tmpa)/(1.-phi1);
     tmpi = ffphi*(1.-phi0)/(1.+ffphi*fcvi[k])/(1.+ffphi*fcvi[k]);
  gsdi[k] =   hsl*(1.-phii[k]-fcvi[k]*tmpi)/(1.-phi1);
     tmpp = ffphi*(1.-phi0)/(1.+ffphi*fcvp[k])/(1.+ffphi*fcvp[k]);
  gsdp[k] =   hsl*(1.-phip[k]-fcvp[k]*tmpp)/(1.-phi1);
  #ifdef FTYS 
     tmpt = ffphi*(1.-phi0)/(1.+ffphi*fcvt[k])/(1.+ffphi*fcvt[k]);
  gsdt[k] =   hsl*(1.-phit[k]-fcvt[k]*tmpt)/(1.-phi1);
  #endif 
  #ifdef FSEDCC
  gga[k] =  hsl*(1.-phia[k])/(1.-phi1);
  ggi[k] =  hsl*(1.-phii[k])/(1.-phi1);
  ggp[k] =  hsl*(1.-phip[k])/(1.-phi1);
  hha[k] = tmpa/(1.-phia[k]); 	 
  hhi[k] = tmpi/(1.-phii[k]); 	 
  hhp[k] = tmpp/(1.-phip[k]); 	 
  #ifdef FTYS
  ggt[k] =  hsl*(1.-phit[k])/(1.-phi1);
  hht[k] = tmpt/(1.-phit[k]);
  #endif
 #endif	 
 }

#ifndef NEWERSN 
 
 for(k=1;k<=NSD;k++){
   if(lea[k] != 0)
     dissa[k] = (rsva[k]-wva[k])*(1.-phi1)*RHOS/MTOKGCACR;
   if(lei[k] != 0)
     dissi[k] = (rsvi[k]-wvi[k])*(1.-phi1)*RHOS/MTOKGCACR;
   if(lep[k] != 0)
     dissp[k] = (rsvp[k]-wvp[k])*(1.-phi1)*RHOS/MTOKGCACR;
   #ifdef FTYS 
   if(lett[k] != 0)
     disst[k] = (rsvt[k]-wvt[k])*(1.-phi1)*RHOS/MTOKGCACR;
   #endif 
 }
#endif

for(k=1;k<=NSD;k++){
     dissm[1][k] = dissa[k]*asva[k]*ab[1];
     dissm[2][k] = dissi[k]*asvi[k]*ab[2];
     dissm[3][k] = dissp[k]*asvp[k]*ab[3];
     #ifdef FTYS 
     dissm[4][k] = disst[k]*asvt[k]*ab[11];
     #endif 
 }

 #ifdef FSEDCC

vvelm(rdvacc,rccsa,rdva,NSD);
 vvelm(rdvicc,rccsi,rdvi,NSD);
 vvelm(rdvpcc,rccsp,rdvp,NSD);
 #ifdef FTYS 
 vvelm(rdvtcc,rccst,rdvt,NSD);
 #endif 

for(k=1;k<=NSD;k++){
     dissmcc[1][k] = rccsa[k]*dissa[k]*asva[k]*ab[1];
     dissmcc[2][k] = rccsi[k]*dissi[k]*asvi[k]*ab[2];
     dissmcc[3][k] = rccsp[k]*dissp[k]*asvp[k]*ab[3];
     #ifdef FTYS 
     dissmcc[4][k] = rccst[k]*disst[k]*asvt[k]*ab[11];
     #endif 
 }
 #endif

#endif

gtha = (1-thbra);       
 gthi = (1-thbra-thbri); 

double kw_dynamic;
 if (WEATHERABILITY_EVOLUTION_ENABLED && t < KW_EVOLUTION_DURATION) {
    double evolution_fraction = t / KW_EVOLUTION_DURATION;
    kw_dynamic = KW_START_VALUE + (KW_END_VALUE - KW_START_VALUE) * evolution_fraction;
 } else {
    kw_dynamic = KW_END_VALUE;
 } 
 
 double nsi_dynamic;
 if (WEATHERING_EVOLUTION_ENABLED && t < nsi_EVOLUTION_DURATION) {
    double nsi_evolution_fraction = t / nsi_EVOLUTION_DURATION;
    nsi_dynamic = nsi_START_VALUE + (nsi_END_VALUE - nsi_START_VALUE) * nsi_evolution_fraction;
 } else {
    nsi = nsi_START_VALUE;
 }  

fvc = 1.0*fvc0;
 
 fsi  =  fvc0*pow(pco2a/pcsi,nsi)* kw_dynamic; 
 
 finc = finc0*pow(pco2a/pcsi,ncc)* kw_dynamic; 

fvccc  = rvccc*fvc;
 fsicc  = rincc*fsi;
 fincc  = rincc*finc;
 fkrgcc = rkrgcc*fkrg;               
 vsclr(fkrgccb,alpcorg*fkrg,rccb,NB); 

#ifdef FSED
 vsclr(exlv,1.0,eplv,NLS);
 exh   = eph;	
if(NOCT >= 6){	
 vsclr(exlvcc,1.0,eplvcc,NLS);
 exhcc = ephcc;	
}
 sdn   = 0.;
#else
 vsclr(exlv,1.0,eclv,NLS);
 exh   = ech;
if(NOCT >= 6){	
 vsclr(exlvcc,1.0,eclvcc,NLS);
 exhcc = echcc;	
}
 sdn   = 1.;
#endif		 

double trans_factor;

t_trans_start = t0;
t_trans_end   = tfinal;

double trans_factor_degree = CONVEYOR_TRANSITION_DEGREE;

if (t_trans_end <= t_trans_start) {
    trans_factor = 0.0;
} else {
    if (t <= t_trans_start) {
        trans_factor = 0.0;
    } else if (t >= t_trans_end) {
        trans_factor = 1.0 * trans_factor_degree;
    } else {
        double progress = (t - t_trans_start) / (t_trans_end - t_trans_start);
        trans_factor = progress * trans_factor_degree;
    }
}

thmfun(dic,dicp,fconv1,fconv2,g_dyn_thc_stepped,trans_factor, 
           g_dyn_tso_stepped,g_dyn_tto_stepped,g_dyn_mxv_stepped,
           g_dyn_mhd_stepped,vb,gtha,thbra,gthi,thbri);

if(NCATM == 1){	
 for(k=1;k<=NTS;k++){
	kk = kkv[k];
 	dicp[kk] += kasv[kk]*(pco2a-pco2[kk])/vb[kk];
 }
}	

 for(k=1;k<=NOC;k++){
     dicp[m1[k]]   +=         -eclv[k]/vb[m1[k]]  ; 
     dicp[m2[k]+3] +=     g_dyn_frei*exlv[k]/vb[m2[k]+3]; 
     dicp[m3[k]+6] +=       oi*exlv[k]/vb[m3[k]+6]; 
     dicp[m3[k]+6] += 0.5*nuwd*ealv[k]/vb[m3[k]+6]; 
 }	
 dicp[10] -=  ech/vb[10];                   
 for(k=7;k<=9;k++){                         
     dicp[k]   +=          exh/vb[k]*gp[k]; 
     dicp[k]   += 0.5*nuwd*eah/vb[k]*gp[k]; 
 }   
#ifdef FSED 
 
 for(k=1;k<=NOC;k++){
     dicp[m1[k]] += 2.*finc*AOC/vb[m1[k]]/NOC;         
     dicp[m1[k]] += 2.*fsi *AOC/vb[m1[k]]/NOC;         
     dicp[m1[k]] -= 1.*fkrg*AOC/vb[m1[k]]/NOC;         
   dicp[m1[k]]   += msumlh(dissm,NOC,k,NSD,1,    ns1)/vb[m1[k]];   
   dicp[m2[k]+3] += msumlh(dissm,NOC,k,NSD,1+ns1,ns2)/vb[m2[k]+3]; 
   dicp[m3[k]+6] += msumlh(dissm,NOC,k,NSD,1+ns2,NSD)/vb[m3[k]+6]; 
 }
#endif

thmfun(alk,alkp,fconv1,fconv2,g_dyn_thc_stepped,trans_factor, 
           g_dyn_tso_stepped,g_dyn_tto_stepped,g_dyn_mxv_stepped,
           g_dyn_mhd_stepped,vb,gtha,thbra,gthi,thbri);
 
 for(k=1;k<=NOC;k++){
   alkp[m1[k]]   +=          -ealv[k]/vb[m1[k]]  +enlv[k]/vb[m1[k]]   ; 
   alkp[m2[k]+3] += g_dyn_frei*(sdn*ealv[k]/vb[m2[k]+3]-enlv[k]/vb[m2[k]+3]); 
   alkp[m3[k]+6] +=   oi*(sdn*ealv[k]/vb[m3[k]+6]-enlv[k]/vb[m3[k]+6]);
   alkp[m3[k]+6] +=	     nuwd*ealv[k]/vb[m3[k]+6]  ; 
 }
 alkp[10] += -eah/vb[10] + enh/vb[10];
 for(k=7;k<=9;k++){                           
     alkp[k] +=  (sdn*eah/vb[k]-enh/vb[k])*gp[k];  
     alkp[k] +=  nuwd*eah/vb[k]*gp[k];
 }
#ifdef FSED 
 
 for(k=1;k<=NOC;k++){
    alkp[m1[k]] += 2.*finc*AOC/vb[m1[k]]/NOC;         
    alkp[m1[k]] += 2.*fsi *AOC/vb[m1[k]]/NOC;         
  alkp[m1[k]]   += 2.*msumlh(dissm,NOC,k,NSD,1,    ns1)/vb[m1[k]];   
  alkp[m2[k]+3] += 2.*msumlh(dissm,NOC,k,NSD,1+ns1,ns2)/vb[m2[k]+3]; 
  alkp[m3[k]+6] += 2.*msumlh(dissm,NOC,k,NSD,1+ns2,NSD)/vb[m3[k]+6]; 
 }
#endif

thmfun(po4,po4p,fconv1,fconv2,g_dyn_thc_stepped,trans_factor, 
           g_dyn_tso_stepped,g_dyn_tto_stepped,g_dyn_mxv_stepped,
           g_dyn_mhd_stepped,vb,gtha,thbra,gthi,thbri);
 
 for(k=1;k<=NOC;k++){
     po4p[m1[k]]   -=      pplv[k]/vb[m1[k]]  ;
     po4p[m2[k]+3] += g_dyn_frei*pplv[k]/vb[m2[k]+3];
     po4p[m3[k]+6] +=   oi*pplv[k]/vb[m3[k]+6];
 }
 po4p[10] -= pph/vb[10];
 for(k=7;k<=9;k++)
     po4p[k]   +=      pph/vb[k]*gp[k]; 

if(NOCT >= 4){	
  if(tsnsflag == 1 && pco2a >= 150.){	

double global_temp_anomaly = sclim * log(pco2a / pcsi) / LOG2;
    
    double high_lat_anomaly, low_lat_anomaly, interm_anomaly, deep_anomaly;
    
    if(POLAR_AMPLIFICATION){
     const double polar_amp_factor = 1.6; 
     const double low_lat_factor   = 0.8; 
     const double interm_factor    = 0.5; 
     const double deep_factor      = 0.2; 
    
     high_lat_anomaly = global_temp_anomaly * polar_amp_factor;
     low_lat_anomaly  = global_temp_anomaly * low_lat_factor;
     interm_anomaly   = global_temp_anomaly * interm_factor;
     deep_anomaly     = global_temp_anomaly * deep_factor;
    
    }else{
    
     high_lat_anomaly = global_temp_anomaly;
     low_lat_anomaly  = global_temp_anomaly;
     interm_anomaly   = global_temp_anomaly;
     deep_anomaly     = global_temp_anomaly;
     
    }

for(k=1;k<=NOC;k++){
      tcbp[m1[k]]   = (tcb0[m1[k]]   + low_lat_anomaly - tcb[m1[k]]) / TAUS;
      tcbp[m2[k]+3] = (tcb0[m2[k]+3] + interm_anomaly - tcb[m2[k]+3]) / TAUI;
      tcbp[m3[k]+6] = (tcb0[m3[k]+6] + deep_anomaly - tcb[m3[k]+6]) / TAUD;
    }
    tcbp[10] = (tcb0[10] + high_lat_anomaly - tcb[10]) / TAUS;
  }
}

if(NOCT >= 5){	
 
 thmfun(dox,doxp,fconv1,fconv2,g_dyn_thc_stepped,trans_factor, 
           g_dyn_tso_stepped,g_dyn_tto_stepped,g_dyn_mxv_stepped,
           g_dyn_mhd_stepped,vb,gtha,thbra,gthi,thbri);
  
 for(k=1;k<=NTS;k++){
	 kk = kkv[k];
     doxp[kk] += vask[kk]*(o2sat[kk]-dox[kk])/vb[kk];
 }	
 
 for(k=1;k<=NOC;k++){
   doxp[m1[k]]   +=                    eplv[k]*REDO2C/vb[m1[k]]  ; 
   doxp[m2[k]+3] -= g_dyn_frei*fmmo[m2[k]+3]*eplv[k]*REDO2C/vb[m2[k]+3]; 
   doxp[m3[k]+6] -=   oi*fmmo[m3[k]+6]*eplv[k]*REDO2C/vb[m3[k]+6]; 
 }	
 doxp[10] +=  eph*REDO2C/vb[10];               
 for(k=7;k<=9;k++){                            
     doxp[k]   -= gp[k]*fmmo[k]*eph*REDO2C/vb[k]; 
 }   	
}

if(NOCT >= 6){	
 
 thmfun(dicc,diccp,fconv1,fconv2,g_dyn_thc_stepped,trans_factor, 
           g_dyn_tso_stepped,g_dyn_tto_stepped,g_dyn_mxv_stepped,
           g_dyn_mhd_stepped,vb,gtha,thbra,gthi,thbri);
 
if(NCCATM == 1){	
 for(k=1;k<=NTS;k++){
	 kk = kkv[k];
	tmp = (alpdg[kk]*pcco2a-alpdb[kk]*rccb[kk]*pco2[kk]);
 	diccp[kk] += kasv[kk]*alpu*tmp/vb[kk];
 }
}	
 
 for(k=1;k<=NOC;k++){
     diccp[m1[k]]   +=         -eclvcc[k]/vb[m1[k]]  ; 
     diccp[m2[k]+3] +=     g_dyn_frei*exlvcc[k]/vb[m2[k]+3]; 
     diccp[m3[k]+6] +=       oi*exlvcc[k]/vb[m3[k]+6]; 
     diccp[m3[k]+6] += 0.5*nuwd*ealvcc[k]/vb[m3[k]+6]; 
 }	
 diccp[10] -=  echcc/vb[10];                   
 for(k=7;k<=9;k++){                            
     diccp[k]   +=          exhcc/vb[k]*gp[k]; 
     diccp[k]   += 0.5*nuwd*eahcc/vb[k]*gp[k]; 
 }
#ifdef FSEDCC 
 
 for(k=1;k<=NOC;k++){
    diccp[m1[k]] += 2.*fincc         *AOC/vb[m1[k]]/NOC;   
    diccp[m1[k]] += 2.*fsicc         *AOC/vb[m1[k]]/NOC;   
    diccp[m1[k]] -= 1.*fkrgccb[m1[k]]*AOC/vb[m1[k]]/NOC;   
  diccp[m1[k]]   += msumlh(dissmcc,NOC,k,NSD,1,    ns1)/vb[m1[k]];   
  diccp[m2[k]+3] += msumlh(dissmcc,NOC,k,NSD,1+ns1,ns2)/vb[m2[k]+3]; 
  diccp[m3[k]+6] += msumlh(dissmcc,NOC,k,NSD,1+ns2,NSD)/vb[m3[k]+6]; 
 }
#endif

} 

if(NCATM == 1){	
 for(k=1;k<=NTS;k++)
 	catmp -= kasv[kkv[k]]*(pco2a-pco2[kkv[k]])/AOC; 

#ifdef FSED
    catmp +=  fvc - finc - 2.*fsi + fkrg;           
#endif

if(ffflag == 1)
    catmp += fems/AOC;    
	
} 

if(NCCATM == 1){	
 for(k=1;k<=NTS;k++){
         kk = kkv[k];
	 	tmp = (alpdg[kk]*pcco2a-alpdb[kk]*rccb[kk]*pco2[kk]);
 	ccatmp -= kasv[kk]*alpu*tmp/AOC; 
 }

#ifdef FSED
    ccatmp +=  fvccc - fincc - 2.*fsicc + fkrgcc;           
#endif	

if(ffflag == 1)
    ccatmp += femscc/AOC;    
	
} 	

if(cinpflag){	
 if(t > tcin0 && t < tcin0+tcspan){
     catmp +=        cinp*1.e15/12./AOC/tcspan;
    ccatmp += rccinp*cinp*1.e15/12./AOC/tcspan;
 }
}

for(k=1;k<=NB;k++){
    yp[k]      = dicp[k];
    yp[k+1*NB] = alkp[k];
    yp[k+2*NB] = po4p[k]/MMTOM; 
 }

if(NOCT >= 4){	
 for(k=1;k<=NB;k++)
    yp[k+3*NB] = tcbp[k]/TSCAL; 
}

if(NOCT >= 5){	
 for(k=1;k<=NB;k++)
    yp[k+4*NB] = doxp[k];       
}

if(NOCT >= 6){	
 for(k=1;k<=NB;k++)
    yp[k+5*NB] = diccp[k]/CNTI; 
}

if(NCATM == 1){	
 	
 yp[NOCT*NB+1] = catmp*CNTI;    
}

if(NCCATM == 1){	
 	
 yp[NOCT*NB+2] = ccatmp;        
}

#ifdef FSED

for(k=1;k<=NSD;k++){
     fcvap[k]  = fba[k]*rscva[k] - fba[k]*rdva[k] - wcva[k];
     fcvap[k] /= gsda[k];
     fcvip[k]  = fbi[k]*rscvi[k] - fbi[k]*rdvi[k] - wcvi[k];
     fcvip[k] /= gsdi[k];
     fcvpp[k]  = fbp[k]*rscvp[k] - fbp[k]*rdvp[k] - wcvp[k];
     fcvpp[k] /= gsdp[k];
     #ifdef FTYS  
     fcvtp[k]  = fbt[k]*rscvt[k] - fbt[k]*rdvt[k] - wcvt[k];
     fcvtp[k] /= gsdt[k];
     #endif	 
 }

for(k=1;k<=NSD;k++){
    yp[NOATM+k]       = fcvap[k];
    yp[NOATM+k+1*NSD] = fcvip[k];
    yp[NOATM+k+2*NSD] = fcvpp[k];
    #ifdef FTYS  
    yp[NOATM+k+3*NSD] = fcvtp[k];
    #endif
 }

 #ifdef FSEDCC

#define NEWSEDCC
 #ifdef NEWSEDCC
 for(k=1;k<=NSD;k++){
     fccvap[k]  = fba[k]*rscvacc[k] - fba[k]*rdvacc[k] - wcvacc[k];
     fccvip[k]  = fbi[k]*rscvicc[k] - fbi[k]*rdvicc[k] - wcvicc[k];
     fccvpp[k]  = fbp[k]*rscvpcc[k] - fbp[k]*rdvpcc[k] - wcvpcc[k];
     fccvap[k] /= gga[k];
     fccvip[k] /= ggi[k];
     fccvpp[k] /= ggp[k];
     fccvap[k] += 1.*fccva[k]*hha[k]*fcvap[k];
     fccvip[k] += 1.*fccvi[k]*hhi[k]*fcvip[k];
     fccvpp[k] += 1.*fccvp[k]*hhp[k]*fcvpp[k];
     #ifdef FTYS  
     fccvtp[k]  = fbt[k]*rscvtcc[k] - fbt[k]*rdvtcc[k] - wcvtcc[k];
     fccvtp[k] /= ggt[k];
     fccvtp[k] += 1.*fccvt[k]*hht[k]*fcvtp[k];
     #endif	 
 }
 #else 
 for(k=1;k<=NSD;k++){
     fccvap[k]  = fba[k]*rscvacc[k] - fba[k]*rdvacc[k] - wcvacc[k];
     fccvap[k] /= gsda[k];
     fccvip[k]  = fbi[k]*rscvicc[k] - fbi[k]*rdvicc[k] - wcvicc[k];
     fccvip[k] /= gsdi[k];
     fccvpp[k]  = fbp[k]*rscvpcc[k] - fbp[k]*rdvpcc[k] - wcvpcc[k];
     fccvpp[k] /= gsdp[k];
	 #ifdef FTYS  
     fccvtp[k]  = fbt[k]*rscvtcc[k] - fbt[k]*rdvtcc[k] - wcvtcc[k];
     fccvtp[k] /= gsdt[k];
     #endif	 
 }
#endif

for(k=1;k<=NSD;k++){
    yp[NOATM+k+(3+KTY)*NSD] = fccvap[k]/CNTI; 
    yp[NOATM+k+(4+KTY)*NSD] = fccvip[k]/CNTI; 
    yp[NOATM+k+(5+KTY)*NSD] = fccvpp[k]/CNTI; 
    #ifdef FTYS  
    yp[NOATM+k+(6+KTY)*NSD] = fccvtp[k]/CNTI; 
    #endif
 }

 #endif 
#endif 

free_dvector(eplv,1,NLS);
 free_dvector(ealv,1,NLS);
 free_dvector(enlv,1,NLS);
 free_dvector(pplv,1,NLS);
 free_dvector(eclv,1,NLS);
 free_dvector(exlv,1,NLS);
 free_dvector(co2,1,NB);
 free_dvector(pco2,1,NB);
 free_dvector(co3,1,NB);
 free_dvector(hpls,1,NB);
 free_dvector(ph,1,NB);
 free_dvector(kh,1,NB);
 free_dvector(o2sat,1,NB);
 free_dvector(kasv0,1,NB);
 free_dvector(kasv,1,NB);
 free_dvector(vask0,1,NB);
 free_dvector(vask,1,NB);
 free_dvector(fmmo,1,NB);
 free_dvector(rccb,1,NB);
 free_dvector(alpdb,1,NB);
 free_dvector(alpdg,1,NB);
 free_dvector(alpcb,1,NB);
 free_dvector(eplvcc,1,NLS);
 free_dvector(ealvcc,1,NLS);
 free_dvector(eclvcc,1,NLS);
 free_dvector(exlvcc,1,NLS);
 free_dvector(fkrgccb,1,NB);

free_dvector(dic,1,NB);
 free_dvector(alk,1,NB);
 free_dvector(po4,1,NB);
 free_dvector(tcb,1,NB);
 free_dvector(dox,1,NB);
 free_dvector(dicc,1,NB);
 free_dvector(dicp,1,NB);
 free_dvector(alkp,1,NB);
 free_dvector(po4p,1,NB);
 free_dvector(tcbp,1,NB);
 free_dvector(doxp,1,NB);
 free_dvector(diccp,1,NB);
#ifdef FSED
 free_dvector(fcva,1,NSD);
 free_dvector(fcvi,1,NSD);
 free_dvector(fcvp,1,NSD);
 free_dvector(fcvap,1,NSD);
 free_dvector(fcvip,1,NSD);
 free_dvector(fcvpp,1,NSD);
 #ifdef FTYS
 free_dvector(fcvt,1,NSD);
 free_dvector(fcvtp,1,NSD);
 #endif
 #ifdef FSEDCC
 free_dvector(fccva,1,NSD);
 free_dvector(fccvi,1,NSD);
 free_dvector(fccvp,1,NSD);
 free_dvector(fccvap,1,NSD);
 free_dvector(fccvip,1,NSD);
 free_dvector(fccvpp,1,NSD);
 #ifdef FTYS
 free_dvector(fccvt,1,NSD);
 free_dvector(fccvtp,1,NSD);
 #endif
 #endif
 free_dvector(fprva,1,NSD);
 free_dvector(fprvi,1,NSD);
 free_dvector(fprvp,1,NSD);
 free_dvector(frrfa,1,NSD);
 free_dvector(frrfi,1,NSD);
 free_dvector(frrfp,1,NSD);

 free_dvector(tsedv,1,NSD);
 free_dvector(ssedv,1,NSD);

 free_dmatrix(co3satm,1,NOC,1,NSD);

 free_dvector(omva,1,NSD);
 free_dvector(omvi,1,NSD);
 free_dvector(omvp,1,NSD);

 free_ivector(kda,1,NSD);
 free_ivector(kdi,1,NSD);
 free_ivector(kdp,1,NSD);

 free_dvector(phia,1,NSD);
 free_dvector(phii,1,NSD);
 free_dvector(phip,1,NSD);

 free_dvector(rscva,1,NSD);
 free_dvector(rscvi,1,NSD);
 free_dvector(rscvp,1,NSD);

 free_dvector(rsrva,1,NSD);
 free_dvector(rsrvi,1,NSD);
 free_dvector(rsrvp,1,NSD);

 free_dvector(rsva,1,NSD);
 free_dvector(rsvi,1,NSD);
 free_dvector(rsvp,1,NSD);

 free_dvector(dka,1,NSD);
 free_dvector(dki,1,NSD);
 free_dvector(dkp,1,NSD);

 free_dvector(dissa,1,NSD);
 free_dvector(dissi,1,NSD);
 free_dvector(dissp,1,NSD);

 free_dvector(rdva,1,NSD);
 free_dvector(rdvi,1,NSD);
 free_dvector(rdvp,1,NSD);

 free_dvector(wva,1,NSD);
 free_dvector(wvi,1,NSD);
 free_dvector(wvp,1,NSD);

 free_ivector(lea,1,NSD);
 free_ivector(lei,1,NSD);
 free_ivector(lep,1,NSD);

 free_dvector(wcva,1,NSD);
 free_dvector(wcvi,1,NSD);
 free_dvector(wcvp,1,NSD);

 free_dvector(fba,1,NSD);
 free_dvector(fbi,1,NSD);
 free_dvector(fbp,1,NSD);

 free_dvector(gsda,1,NSD);
 free_dvector(gsdi,1,NSD);
 free_dvector(gsdp,1,NSD);

 free_ivector(jja,1,NSD);
 free_ivector(jji,1,NSD);
 free_ivector(jjp,1,NSD);

 free_dvector(fdr,1,NOC);
 free_dvector(fshva,1,NSD);
 free_dvector(fshvi,1,NSD);
 free_dvector(fshvp,1,NSD);

 #ifdef FTYS
  free_dvector(fprvt,1,NSD);
  free_dvector(frrft,1,NSD);
  free_dvector(omvt,1,NSD);
  free_ivector(kdt,1,NSD);
  free_dvector(phit,1,NSD);
  free_dvector(rscvt,1,NSD);
  free_dvector(rsrvt,1,NSD);
  free_dvector(rsvt,1,NSD);
  free_dvector(dkt,1,NSD);
  free_dvector(disst,1,NSD);
  free_dvector(rdvt,1,NSD);
  free_dvector(wvt,1,NSD);
  free_ivector(lett,1,NSD);
  free_dvector(wcvt,1,NSD);
  free_dvector(fbt,1,NSD);
  free_dvector(gsdt,1,NSD);
  free_ivector(jjt,1,NSD);
  free_dvector(fshvt,1,NSD);
 #endif

 free_dmatrix(dissm,1,NOC,1,NSD);
 #ifdef FSEDCC
 free_dvector(rccsa,1,NSD);
 free_dvector(rccsi,1,NSD);
 free_dvector(rccsp,1,NSD);

 free_dvector(fpracc,1,NSD);
 free_dvector(fpricc,1,NSD);
 free_dvector(fprpcc,1,NSD);

 free_dvector(rscvacc,1,NSD);
 free_dvector(rscvicc,1,NSD);
 free_dvector(rscvpcc,1,NSD);

 free_dvector(rdvacc,1,NSD);
 free_dvector(rdvicc,1,NSD);
 free_dvector(rdvpcc,1,NSD);

 free_dvector(wcvacc,1,NSD);
 free_dvector(wcvicc,1,NSD);
 free_dvector(wcvpcc,1,NSD);

 free_dvector(gga,1,NSD);
 free_dvector(ggi,1,NSD);
 free_dvector(ggp,1,NSD);

 free_dvector(hha,1,NSD);
 free_dvector(hhi,1,NSD);
 free_dvector(hhp,1,NSD);

 #ifdef FTYS
  free_dvector(rccst,1,NSD);
  free_dvector(fprtcc,1,NSD);
  free_dvector(rscvtcc,1,NSD);
  free_dvector(rdvtcc,1,NSD);
  free_dvector(wcvtcc,1,NSD);
  free_dvector(ggt,1,NSD);
  free_dvector(hht,1,NSD);
 #endif

 free_dmatrix(dissmcc,1,NOC,1,NSD);
 #endif
#endif

}

void jacobn(double x,double *y,double *dfdx,double **dfdy,int n)
{
 int i,k;
 double *ye,*dydx,*dydxe,epsj;

 ye=dvector(1,n);     
 dydx=dvector(1,n);   
 dydxe=dvector(1,n);  

for (i=1;i<=n;i++) dfdx[i]=0.0;

derivs(x,y,dydx);

for(i=1;i<=n;i++)
    ye[i] = y[i];

for(k=1;k<=n;k++){     
	
	epsj   = epslvr; 
    ye[k] += epsj;
	derivs(x,ye,dydxe); 
    for(i=1;i<=n;i++){  
      dfdy[i][k] = (dydxe[i]-dydx[i])/epsj; 
      
	}
	ye[k] = y[k];  
                   
 }
 free_dvector(ye,1,n);
 free_dvector(dydx,1,n);
 free_dvector(dydxe,1,n);
}

void ferrwrt(char error_text[])
 {
 fflush(stdout);
 fflush(stderr);
 fprintf(stderr,"\n");	 
 fprintf(stderr,"@ ======================== Error.\n");
 fprintf(stderr,"%s\n",error_text);
 if(kount > 0){
   
   fprintf(stderr,"Writing output (.dat) files for error check\n");
   writedat(tmv,yy,kount,tcb0,spm,cac,mgc,s4c,dsv,zv,nz,svrestart,fpsvstr);
 } else {
   fprintf(stderr,"Nothing to write yet.\n");
  }
 fprintf(stderr,"@ ====================== Exiting.\n");
 fprintf(stderr,"  Errare humanum est.\n");
 exit(1);
 }

