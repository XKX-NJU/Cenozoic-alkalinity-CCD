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
#include <stdio.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include "defs.h"
#include "utils.h"

#include "common.h"

void initfree(int flag)
{
 int i,k;
 char mssg[BUFSIZ];
 double d13cvc,d13cin,d13ckrg,kspv[3];
	
 FILE *fpout;

 time_t timer;

#ifdef FTYS 
 
 double fanoc[NOC+1] = {0,0.15,.14,.52,0.09};
 	
 double fdvol[3+1]   = {0,0.16,.16,.68};
 double vres;	
#else
 
 double fanoc[NOC+1] = {0,0.26,.18,.46};
#endif
 double fhl = 0.1; 	

double hlid[3+1] = {0,100.,900.,(HAV-1000.)};

#ifdef FTYS 
 double tc3[3+1] = {0,25.,16.,12.}; 
 double tct[3+1] = {0,18.,14.,12.}; 
#else
 double tc3[3+1] = {0,20.,10.,2.};  
#endif	

#ifdef FTYS 
 double  mv0[KOC+1]={0,3.5e6,3.5e6,7.0e6,3.2e6,2.e6}; 
 double mhd0[NOC+1]={0,4.0e6,4.0e6,6.e6,0.7e6};       	 
#else
 double  mv0[KOC+1]={0,5.5e6,4.5e6,6.5e6}; 
 double mhd0[NOC+1]={0,3.0e6,2.0e6,8.0e6}; 	 
#endif

double gp0[NOC+1]={0,0.3,0.3,0.4};

#ifdef FSED
	
 int *indxv;
 double gam,dz;

double dsv0[NSD+1]={0,.1,.6,1.,1.5,2.,2.5,3.,3.5,4.,4.5,5.,5.5,6.5};

#ifdef FTYS 

double asva0[NSD+1]={0,1.1407,10.0216,8.7160,6.3724,4.7915,3.4973,
	          12.2935,10.7438,8.4983,11.4134,11.0948,11.4167,1.e-6};
 double asvi0[NSD+1]={0,0.2501,5.5345,5.5145,8.9550,4.6283,6.5361,
	           11.7221,12.6050,14.6295,13.8384,8.0807,7.7057,1.e-6};
 double asvp0[NSD+1]={0,0.1673,2.8333,3.0599,2.5389,1.4218,5.0153,
	          9.8023,14.0117,10.1975,20.0019,13.7155,17.2346,1.e-6};
 double asvt0[NSD+1]={0,7.0534,46.5363,22.4068,7.1501,2.4261,3.9946,
	               2.7063,0.8532,0.9814,3.0802,2.3583,0.4533,1.e-6};
#else	

double asva0[NSD+1]={0,7.0297,5.1729,1.9106,2.3882,4.2988,4.2988,  
	         9.6711,9.6711,16.2389,16.2389,11.1712,11.1712,0.7388};
 double asvi0[NSD+1]={0,3.5710,2.6844,1.5907,1.9884,5.0146,5.0146,
	         12.6299,12.6299,18.3221,18.3221,8.4957,8.4957,1.2407};
 double asvp0[NSD+1]={0,1.6358,2.5901,1.4484,1.8105,3.4372,3.4372,
	       10.9275,10.9275,17.5411,17.5411,13.4784,13.4784,1.7468};
#endif 
#endif 

if(flag == 1){

 timer=time(NULL);
 printf("%s\n",asctime(localtime(&timer)));
 printf("  Heus!\n\n");	 
 printf("   ************************************************\n");	
 printf("   * LOSCAR V %s                  %2d/%4d      *\n",
        VLOSCAR,VMONTH,VYEAR);	
 printf("   *                                              *\n");		 
 printf("   * Richard E. Zeebe                             *\n");		 
 printf("   * SOEST, University of Hawaii                  *\n");		 
 printf("   * Honolulu, HI 96822, USA                      *\n");		 
 printf("   * loscar.model@gmail.com                       *\n");		 
 printf("   *                                              *\n");		 
 printf("   * LOSCAR: Long-term Ocean-atmosphere-Sediment  *\n");		 
 printf("   * CArbon cycle Reservoir Model                 *\n");		 
 printf("   *                                              *\n");		 
 printf("   * LOSCAR comes with ABSOLUTELY NO WARRANTY.    *\n");		 
 printf("   * Use at your own risk. DO NOT DISTRIBUTE.     *\n");		 
 printf("   *                                              *\n");		 
 printf("   ************************************************\n");	

#ifdef FTYS
 printf("\n@ This is the PALEO setup including Tethys\n");
#else
 printf("\n@ This is the MODERN setup\n");
#endif
	 
 printf("\n@ No. ocean basins         : %3d",NOC);
 printf("\n@ No. ocean boxes          : %3d",NB);
 printf("\n@ No. ocean tracers        : %3d",NOCT);
 printf("\n@ Atmospheric Carbon       : %3d",NCATM);
 printf("\n@ Atmospheric Carbon-13    : %3d",NCCATM);
 printf("\n@ No. sediment depth levels: %3d",NSD);
 printf("\n@ No. sediment C-13 levels : %3d",NSDCC);
 printf("\n@ No. equations            : %3d",NEQ);
 printf("\n");

ldrestart = 1;
 
 svrestart = 0;
 
 ffflag    = 0; 
 
 tsnsflag  = 0;
 	
 cinpflag  = 0;

strcpy(fpldstr,"dat/y0preind-2.0.4.dat");   	 
 strcpy(fpsvstr,"dat/y0preind-2.0.x.dat");   
 strcpy(ffldstr,"dat/Emss/1000_0500.dat"); 

#ifdef FTYS
 ldrestart = 1;	
 ffflag    = 0;	 
 cinpflag  = 0; 
 strcpy(fpldstr,"dat/y0prepetm-2.0.4.dat"); 
 strcpy(fpsvstr,"dat/y0prepetm-2.0.x.dat"); 
#endif	 

sclim = 3.0;

#ifdef FTYS 
    fconv1 = 3;             
    thc   = 25.e6*YTOSEC;  
    tto    = 02.e6*YTOSEC;  
#else       
    fconv1 = 3;             
    thc   = 20.e6*YTOSEC;  
    tto    = 0.0;
#endif

#ifdef FTYS 
    fconv2 = 1;            
#else       
    fconv2 = 1;            
#endif

t_trans_start = 0; 
t_trans_end   = 1e6;

tso = 0.0; 

thbra = 0.20;  
thbri = 0.20;  

#ifdef FTYS
 t0     = 0.0; 
 tfinal = 200.e3; 

#else	 
 t0     = 0.0;        
 tfinal = 20000.0;    

#endif

thbra = 0.20;  
 thbri = 0.20;  

#ifdef FTYS 
 t0     = 0.0   ;  
 tfinal = 200.e3; 	 
#else	 
 t0     = 1700.00;  
 tfinal = 3000.00; 	 
#endif	 
 
 epslvr  = 1.e-04;             
 kmax    = 1000;              
 dxsav   = (tfinal-t0)/kmax;  
 h1slv   = 0.01;              
 hminslv = 0.00;              

fcsml = 0.05;	 

ystart = dvector(1,NEQ);        
 vb     = dvector(1,NB);         
 ab     = dvector(1,NB);         
 hb     = dvector(1,NB);         
 kkv    = ivector(1,NTS);         
 kiv    = ivector(1,NOC);         
 mxv    = dvector(1,KOC);        
 mhd    = dvector(1,NOC);        
 gp     = dvector(1,NB);         
 hgssv  = dvector(1,NB);         
 tcb0   = dvector(1,NB);	     
 tcb0c  = dvector(1,NB);	     
 salv   = dvector(1,NB);         
 prsv   = dvector(1,NB);         
 spm    = dmatrix(1,NB,1,2);     
 fdapi  = dvector(1,3);          

#ifdef FTYS	 
 if(NB != 13){
    fprintf(stderr,"\nNB = %d",NB); 
    ferrx("intifree(): set NB (#boxes) to 13");
 }	
#else
 if(NB != 10){
    fprintf(stderr,"\nNB = %d",NB); 
    ferrx("intifree(): set NB (#boxes) to 10");
 }	
#endif

for(k=1;k<=3;k++){
       ab[k]   = fanoc[k]*AOC;	
       ab[k+3] = fanoc[k]*AOC;	
       ab[k+6] = fanoc[k]*AOC;	
 } 
 ab[10] = fhl*AOC;	

#ifdef FTYS 
 for(k=1;k<=3;k++)
       ab[k+10] = fanoc[4]*AOC;	 		 
#endif	 

for(k=1;k<=3;k++){
       hb[k]   = hlid[1];	
       hb[k+3] = hlid[2];	
       hb[k+6] = hlid[3];	
 } 
 hb[10] = 250.;	

#ifdef FTYS 
 for(k=1;k<=2;k++)
       hb[k+10] = hlid[k];			 
 hb[13] = 200.;	            
#endif	

#ifdef FTYS 
  
 vres = VOC-(hlid[1]+hlid[2])*(1.-fhl)*AOC
		   -hb[10]*ab[10]-hb[13]*ab[13];

for(k=1;k<=3;k++)
     hb[k+6] = vres*fdvol[k]/ab[k+6];

vvelm(vb,ab,hb,NB); 
#else	 
 
 vvelm(vb,ab,hb,NB); 

for(k=1;k<=3;k++)
	 vb[k+6] += ab[10]*(HAV-hb[10])/3.;

for(k=1;k<=NB;k++)
       hb[k] = vb[k]/ab[k];	
#endif 

for(k=1;k<=3;k++){
      kkv[k] = k;   
	  kiv[k] = k+3; 
 }
 kkv[4] = 10;	    
#ifdef FTYS
 kkv[5] = 11;	 
 kiv[4] = 12;	 
#endif 	 

for(k=1;k<=3;k++){
       tcb0[k]   = tc3[1];	
       tcb0[k+3] = tc3[2];	
       tcb0[k+6] = tc3[3];	
 } 
 tcb0[10] = 2.;	

#ifdef FTYS 
 for(k=1;k<=3;k++)
       tcb0[k+10] = tct[k];			 
 tcb0[10] = 12.;	
#endif

for(k=1;k<=NB;k++)
       salv[k] = SALOCN;

for(k=1;k<=3;k++){ 
       prsv[k]   =  0.5*hb[k]                 *0.1;  
       prsv[k+3] = (0.5*hb[k+3]+hb[k]        )*0.1;  
       prsv[k+6] = (0.5*hb[k+6]+hb[k]+hb[k+3])*0.1;  
 }
 prsv[10] = 0.5*hb[10]*0.1; 

#ifdef FTYS 
 k = 11;	 
 prsv[k]   =  0.5*hb[k]                 *0.1;  
 prsv[k+1] = (0.5*hb[k+1]+hb[k]        )*0.1;  
 prsv[k+2] = (0.5*hb[k+2]+hb[k]+hb[k+1])*0.1;  
#endif	 

fvec2arr(spm,salv,prsv,NB);

#ifdef FTYS 
 cac = 20.0e-3; 
 mgc = 30.0e-3; 
 s4c = 14.0e-3; 	 
#else
 cac = CAM;
 mgc = MGM;
 s4c = S4M;	 
#endif
 
#ifdef KCORR18
 kspfun(&kspv[1],&kspv[0],25.,35.,0.,CAM,MGM,S4M);		 
 kspfun(&kspv[2],&kspv[0],25.,35.,0.,cac,mgc,s4c);		 
 rksp = kspv[2]/kspv[1];
#endif	 

vsclr(mxv,(3.8*YTOSEC),mv0 ,KOC); 
 vsclr(mhd,(1.3*YTOSEC),mhd0,NOC); 

for(k=1;k<=3;k++)
     fdapi[k] = 00.00; 

eph   = 1.8*ab[10];
#ifdef FTYS 
 rrain = 6.7;       
#else
 rrain = 6.1;       
#endif
#ifdef FSED
 nuwd  = 0.31;      
#else
 nuwd  = 0.0;    
#endif
	 
 fepl  = 0.80;      
 frei  = 0.78;      

fsetv(gp,0.0,NB);
 for(k=1;k<=3;k++)
     gp[k+6] = gp0[k];

nsi   = 0.2;       
#ifdef FTYS 
 pcsi  = 1000.;      
 fvc0  = 05.e12/AOC; 
 fvc0 *= pow(2.,nsi);
#else	 
 pcsi  = 280.;       
 fvc0  = 05.e12/AOC; 
#endif	 

ncc   = 0.40;           
#ifdef FTYS  
 finc0 = 15.83409493e12/AOC;

#else
 finc0 = 1.0*12.e12/AOC; 
#endif

#ifdef FTYS 
 fkrg  = 07.e12/AOC;     
#else
 fkrg  = 10.e12/AOC;     
#endif

#ifdef FTYS 
 d13cvc  =  -4.0;     
 d13cin  =   2.0; 
 d13ckrg = -23.2; 
 epscorg = -33.0; 
#else
 d13cvc  =  -4.0;    
 d13cin  =   1.5; 
 d13ckrg = -21.0; 	
 epscorg = -27.7; 
#endif
 rvccc   =  (d13cvc/1.e3+1.)*RST;
 rincc   =  (d13cin/1.e3+1.)*RST;
 rkrgcc  = (d13ckrg/1.e3+1.)*RST;

cinp   = 1000.;	 
 dccinp = -55.;	 
 rccinp = (dccinp/1.e3+1.)*RST;
 tcin0  = 0.;
 tcspan = 6.e3;

for(k=1;k<=NB;k++)	 
    hgssv[k] = HGUESS;

#ifdef FSED

dsv     = dvector(1,NSD);
 asva    = dvector(1,NSD);     
 asvi    = dvector(1,NSD);     
 asvp    = dvector(1,NSD);     
 klid    = ivector(1,NSD); 
 nlid    = ivector(1,3);   
 fc0a    = dvector(1,NSD);
 fc0i    = dvector(1,NSD);
 fc0p    = dvector(1,NSD);
 phiia   = dvector(1,NSD);     
 phiii   = dvector(1,NSD);     
 phiip   = dvector(1,NSD);
 #ifdef FTYS
 asvt    = dvector(1,NSD);     
 klidt   = ivector(1,NSD); 
 fc0t    = dvector(1,NSD);
 phiit   = dvector(1,NSD);     
 #endif	 
 #ifdef FSEDCC
 fcc0a   = dvector(1,NSD);
 fcc0i   = dvector(1,NSD);
 fcc0p   = dvector(1,NSD);
  #ifdef FTYS
  fcc0t   = dvector(1,NSD);
  #endif	 	 
 #endif	 

frrf  = 0.35;             
 frrf *= 1.e4/1.e3/1.e3;   

ncsd = 2.40;      
 kssd = 20.36e10;  

#ifdef FTYS 
 fsh  = 4.5;       
 nsht = 0.4;       
#else
 fsh  = 1.0;       
#endif	 

vsclr(dsv,1.e3,dsv0,NSD);           

nz = 6500+1; 
 zv = dvector(1,nz);
 dz = (dsv[NSD])/((double)(nz-1));
 for(k=1;k<=nz;k++)
	 zv[k] = (double)(k-1)*dz;

vsclr(asva,0.01,asva0,NSD);         
 vsclr(asvi,0.01,asvi0,NSD);         
 vsclr(asvp,0.01,asvp0,NSD);         
#ifdef FTYS 
 vsclr(asvt,0.01,asvt0,NSD);         
#endif	 

fsetiv(nlid,0,3); 
 indxv   = ivector(1,NSD);
 	 
 for(k=1;k<=NSD;k++)  klid[k]  = 4; 
 	 
 dfind(indxv,dsv,NSD,SMALLEQ,hlid[1],MZBH); 
 for(k=1;k<=NSD;k++){ 
    if(indxv[k] != 0){
		              klid[k]  = 1; 
                      nlid[1] += 1;
	}
 }	 
 	 
 dfind(indxv,dsv,NSD,LARGER,hlid[1]+hlid[2],MZBH); 
 for(k=1;k<=NSD;k++){ 
    if(indxv[k] != 0){
		              klid[k]  = 7; 
                      nlid[3] += 1;
	}
 }	 
 nlid[2] = NSD - nlid[1] - nlid[3];

#ifdef FTYS 
 
 fsetiv(klidt,0,NSD);
 for(k=1;k<=nlid[1];k++)
		 klidt[k] = 11;
 for(k=nlid[1]+1;k<=nlid[1]+nlid[2];k++)
		 klidt[k] = 12;
 for(k=nlid[1]+nlid[2]+1;k<=NSD;k++)
		 klidt[k] = 13;
#endif

phi0    = 0.85;      
 gam     = 0.23;      
 phi1    = phi0-gam;  
 
 hsl  = 0.08;         

 free_ivector(indxv,1,NSD);	 
#endif 	 

 } 

if(flag == 2){

if((tfinal - t0) <= 1.e-8){
    fprintf(stderr,"\n[tstart tfinal]=[%e %e]",t0,tfinal); 
    ferrx("intifree(): Set tfinal > tstart + 1.e-8");
 }	

 if((epslvr - 1.e-4) > DEPS){
    fprintf(stderr,"\nepslvr = %e",epslvr); 
    fwarn("intifree(): Your accuracy (EPSLV) is sloppy!");
 }	

 if((fcsml - 0.01) < DEPS){
    fprintf(stderr,"\nfcsml = %e",fcsml); 
    fwarn("intifree(): Your FCSML value is quite small!");
 }	

 if(kmax < 2 || kmax > (MAXSTP+1)){
    fprintf(stderr,"\nkmax = %d",kmax); 
    sprintf(mssg,"intifree(): Reset kmax. range: 2 to %d",MAXSTP+1);
    ferrx(mssg);
 }	

 if((pcsi - 200. + DEPS) < 0.){
    fprintf(stderr,"\npcsi = %e",pcsi); 
    fwarn("intifree(): Your PCO2SI value is quite small!");
 }	
	 
 if(fepl < (0.70-DEPS) || fepl > (0.95+DEPS)){
    fprintf(stderr,"\nfepl = %e",fepl); 
    fwarn("intifree(): Your FBIOL value is out of range.");
 }	
	 
 if(fsh < (1.0-DEPS) || fsh > (6.0+DEPS)){
    fprintf(stderr,"\nfsh = %e",fsh); 
    fwarn("intifree(): Your FSHLF value is out of range.");
 }	

 if(cac <= 1.e-12 || mgc <= 1.e-12 || s4c <= 1.e-12){
    fprintf(stderr,"\ncac = %e",cac); 
    ferrx("intifree(): CALC and/or MAGN and/or SULF too small. Increase.");
 }	

 tmv    = dvector(1,kmax);       
 yy     = dmatrix(1,NEQ,1,kmax); 

if(cntrfflag == 1){	 
    	 
    for(k=1;k<=NB;k++)
	    tcb0[k] = tcb0c[k];
 }
 
 fvec2arr(spm,salv,prsv,NB);	 
 	 
 dxsav  = (tfinal-t0)/kmax;  
 
 } 

if(flag == 3){

for(k=1;k<=NB;k++){
   if(ystart[k+1*NB] > ystart[k]*HALK2DIC){
	  fprintf(stderr,"\nBox No. %d: ALK/DIC > %.2f",k,HALK2DIC);
	  fwarn("intifree(): Your ALK/DIC ratio is high. csys() may abort.");
      break;
   }	 
 } 
 
 if(ystart[2*NB+10] < 0.5){
      fprintf(stderr,"\nHighLat PO4 = %e mmol/m3",ystart[2*NB+10]);
      fwarn("intifree(): Your HighLat PO4 is low. derivs() may abort.");
 }

fpout = fopen("parms.out","w");
 if(fpout == NULL) 
	ferrx("initfree(): Can't open file 'parms.out'");
	 
 fprintf(fpout,"%d ffflag  \n",ffflag);
 fprintf(fpout,"%d tsnsflag\n",tsnsflag);
 fprintf(fpout,"%e sclim   \n",sclim);
 for(k=1;k<=3;k++)
 fprintf(fpout,"%f fdapi[%d]\n",fdapi[k],k);
 fprintf(fpout,"%e fcsml   \n",fcsml);
 fprintf(fpout,"%e epslvr  \n",epslvr);
 fprintf(fpout,"%d kmax    \n",kmax);
 fprintf(fpout,"%f dxsav   \n",dxsav);
 for(k=1;k<=NB;k++)
 fprintf(fpout,"%e vb[%d]  \n",vb[k],k);
 for(k=1;k<=NB;k++)
 fprintf(fpout,"%e ab[%d]  \n",ab[k],k);
 for(k=1;k<=NB;k++)
 fprintf(fpout,"%e hb[%d]  \n",hb[k],k);
 for(k=1;k<=NB;k++)
 fprintf(fpout,"%e tcb0[%d]\n",tcb0[k],k);
 for(k=1;k<=NB;k++)
 fprintf(fpout,"%e salv[%d]\n",salv[k],k);
 for(k=1;k<=NB;k++)
 fprintf(fpout,"%e prsv[%d]\n",prsv[k],k);
 fprintf(fpout,"%e t0      \n",t0);
 fprintf(fpout,"%e tfinal  \n",tfinal);
 fprintf(fpout,"%e cinp    \n",cinp);
 fprintf(fpout,"%e dccinp  \n",dccinp);
 fprintf(fpout,"%e rccinp  \n",rccinp);
 fprintf(fpout,"%e tcin0   \n",tcin0);
 fprintf(fpout,"%e tcspan  \n",tcspan);
 fprintf(fpout,"%e pcsi    \n",pcsi);
 fprintf(fpout,"%e thc0    \n",thc0);
 fprintf(fpout,"%e thc     \n",thc);
 fprintf(fpout,"%e thbra   \n",thbra);
 fprintf(fpout,"%e fepl    \n",fepl);
 fprintf(fpout,"%e eph     \n",eph);
 fprintf(fpout,"%e rrain   \n",rrain);
 fprintf(fpout,"%e fsh     \n",fsh);	 
 fprintf(fpout,"%e fvc0    \n",fvc0);	 
 fprintf(fpout,"%e finc0   \n",finc0);	 
 fprintf(fpout,"%e fkrg    \n",fkrg);	 
 fprintf(fpout,"%e cac     \n",cac);	 
 fprintf(fpout,"%e mgc     \n",mgc);
 fprintf(fpout,"%e s4c     \n",s4c);	 
 for(k=1;k<=KOC;k++)
 fprintf(fpout,"%e mxv[%d] \n",mxv[k],k);
 for(k=1;k<=NOC;k++)
 fprintf(fpout,"%e mhd[%d] \n",mhd[k],k);
#ifdef FSED
 fprintf(fpout,"%e ncsd     \n",ncsd);	 
 fprintf(fpout,"%e kssd     \n",kssd);	 
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e dsv[%d]  \n",dsv[k],k);
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e asva[%d] \n",asva[k],k);
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e asvi[%d] \n",asvi[k],k);
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e asvp[%d] \n",asvp[k],k);
#ifdef FTYS
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e asvt[%d] \n",asvt[k],k);
#endif		 
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%d klid[%d] \n",klid[k],k);
 for(k=1;k<=3;k++)
 fprintf(fpout,"%d nlid[%d] \n",nlid[k],k);
#ifdef FTYS
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%d klidt[%d] \n",klidt[k],k);
#endif		 
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e phiia[%d] \n",phiia[k],k);
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e phiii[%d] \n",phiii[k],k);
 for(k=1;k<=NSD;k++)
 fprintf(fpout,"%e phiip[%d] \n",phiip[k],k);
#endif		 
 fclose(fpout);	

#ifdef FSED
 	 
 fpout = fopen("dsv.out","w");
 if(fpout == NULL) 
	ferrx("initfree(): Can't open file 'dsv.out'");
 for(k=1;k<=NSD;k++)
    fprintf(fpout,"%e\n",dsv[k]);	 
 fclose(fpout);	

fpout = fopen("zv.out","w");
 if(fpout == NULL) 
	ferrx("initfree(): Can't open file 'zv.out'");
 for(k=1;k<=nz;k++)
    fprintf(fpout,"%e\n",zv[k]);	 
 fclose(fpout);	
#endif		 

fpout = fopen("ystart.out","w");
 if(fpout == NULL) 
	ferrx("initfree(): Can't open file 'ystart.out'");
	 
 for(i=1;i<=NEQ;i++)
     fprintf(fpout,"%e ystart[%d] \n",ystart[i],i);
 fclose(fpout);	

 } 

if(flag == 4){

 free_dvector(ystart,1,NEQ);
 free_dvector(vb,1,NB);
 free_dvector(ab,1,NB);
 free_dvector(hb,1,NB);
 free_ivector(kkv,1,NTS);	 
 free_ivector(kiv,1,NOC);	 
 free_dvector(mxv,1,KOC);
 free_dvector(mhd,1,NOC);
 free_dvector(gp,1,NB);
 free_dvector(hgssv,1,NB);
 free_dvector(tcb0,1,NB);
 free_dvector(tcb0c,1,NB);
 free_dvector(salv,1,NB);
 free_dvector(prsv,1,NB);
 free_dmatrix(spm,1,NB,1,2);
 free_dvector(fdapi,1,3);
 free_dvector(tmv,1,kmax);
 free_dmatrix(yy,1,NEQ,1,kmax);
	 
 if(ffflag == 1){	 
   free_dvector(tems,1,ltem);
   free_dvector(yems,1,ltem);	 
 }	 

#ifdef FSED
 free_dvector(dsv,1,NSD);
 free_dvector(zv,1,nz);
 free_dvector(asva,1,NSD);
 free_dvector(asvi,1,NSD);
 free_dvector(asvp,1,NSD);
 free_ivector(klid,1,NSD);
 free_ivector(nlid,1,3);
 free_dvector(fc0a,1,NSD);
 free_dvector(fc0i,1,NSD);
 free_dvector(fc0p,1,NSD);	 
 free_dvector(phiia,1,NSD);
 free_dvector(phiii,1,NSD);
 free_dvector(phiip,1,NSD);
 #ifdef FTYS
 free_dvector(asvt,1,NSD);
 free_ivector(klidt,1,NSD);
 free_dvector(fc0t,1,NSD);
 free_dvector(phiit,1,NSD);
 #endif	 
 #ifdef FSEDCC
 free_dvector(fcc0a,1,NSD);
 free_dvector(fcc0i,1,NSD);
 free_dvector(fcc0p,1,NSD);	 
  #ifdef FTYS
  free_dvector(fcc0t,1,NSD);
  #endif 	
 #endif	
#endif 

 printf("\n");
 printf("   ************************************************\n");	
 printf("   * LOSCAR V %s  Done.                        *\n",VLOSCAR);	
 printf("   ************************************************\n\n");	
 printf("  Nunc est bibendum.\n\n");
 timer=time(NULL);
 printf("%s",asctime(localtime(&timer)));
	 
 }  

}

