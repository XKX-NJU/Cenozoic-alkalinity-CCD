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
#include "defs.h"
#include "utils.h"

#include "common.h"

void initstart()
{
 int i,k,kfin,ktmp,lk=0,rdflag=1;
 double *onv,*dic0,*alk0,*po40,catm0,*d13c0,*rccb0,*dicc0,
	     d13catm0,ccatm0,*dtmp;
 char mssg[BUFSIZ];	
	
 FILE *fpld;

#ifdef FSED
 double ffphi,*mc0a,*mc0i,*mc0p;
 #ifdef FTYS	 
 double *mc0t;
 #endif
#endif

double d13clid[NOC+1] = {0,2.35,0.5,0.67};

for(i=1;i<=NEQ;i++)
    ystart[i] = XDBG; 

onv   = dvector(1,NB);
 dic0  = dvector(1,NB);
 alk0  = dvector(1,NB);
 po40  = dvector(1,NB);
 d13c0 = dvector(1,NB);
 rccb0 = dvector(1,NB);
 dicc0 = dvector(1,NB);

fsetv(onv,1.0,NB);

vsclr(dic0,(2.30*1.e-3*RHO),onv,NB); 

vsclr(alk0,(2.40*1.e-3*RHO),onv,NB); 

#ifdef FTYS	
#define PO4PE (0.87*1.0133122)	
 vsclr(po40,(2.50*1.e-3*PO4PE),onv,  NB); 
#else
 vsclr(po40,(2.50*1.e-3*0.87) ,onv,  NB); 
#endif	
 vsclr(po40,      (1.   *RHO) ,po40 ,NB); 

if(NOCT >= 6){

for(k=1;k<=3;k++){
       d13c0[k]   = d13clid[1];	
       d13c0[k+3] = d13clid[2];	
       d13c0[k+6] = d13clid[3];	
 } 
 d13c0[10] = 1.63;	
#ifdef FTYS
 for(k=1;k<=3;k++)
       d13c0[k+10]   = d13clid[k];	
#endif 	
 for(k=1;k<=NB;k++)
		rccb0[k] = (d13c0[k]/1e3+1.)*RST;
 vvelm(dicc0,rccb0,dic0,NB); 
}

for(k=1;k<=NB;k++){
	 ystart[k]      = dic0[k];
	 ystart[k+1*NB] = alk0[k];
	 ystart[k+2*NB] = po40[k];
     kfin = k+2*NB;
 }

if(NOCT >= 4){

for(k=1;k<=NB;k++){
	 ystart[k+3*NB] = tcb0[k]/TSCAL; 
     kfin = k+3*NB;
 }	
} 

if(NOCT >= 5){
 
 for(k=1;k<=NB;k++){
	 ystart[k+4*NB] = 0.2; 
     kfin = k+4*NB;
 }	
} 

if(NOCT >= 6){
 	
 for(k=1;k<=NB;k++){                 
	 ystart[k+5*NB] = dicc0[k]/CNTI; 
     kfin = k+5*NB;
 }	
} 

if(NCATM == 1){
 catm0 = 280.*PPMTOMMSQ; 

ystart[NOCT*NB+1] = catm0*CNTI; 
 kfin = NOCT*NB+1;
}

if(NCCATM == 1){
 
 d13catm0 = -6.45;
 ccatm0   = catm0*(d13catm0/1e3+1.)*RST;	
 ystart[NOCT*NB+2] = ccatm0;    
 kfin = NOCT*NB+2;
}

 free_dvector(onv,1,NB);
 free_dvector(dic0,1,NB);
 free_dvector(alk0,1,NB);
 free_dvector(po40,1,NB);
 free_dvector(d13c0,1,NB);
 free_dvector(rccb0,1,NB);
 free_dvector(dicc0,1,NB);

#ifdef FSED
 mc0a   = dvector(1,NSD);
 mc0i   = dvector(1,NSD);
 mc0p   = dvector(1,NSD);
#ifdef FTYS
 mc0t   = dvector(1,NSD);
#endif

fsetv(fc0a,0.46,NSD);
 fsetv(fc0i,0.46,NSD);
 fsetv(fc0p,0.46,NSD);
#ifdef FTYS	 
 fsetv(fc0t,0.46,NSD);
#endif

for(k=1;k<=NSD;k++){
	 ystart[NOATM+k]       = fc0a[k];
	 ystart[NOATM+k+1*NSD] = fc0i[k];
	 ystart[NOATM+k+2*NSD] = fc0p[k];	 
     kfin = NOATM+k+2*NSD;
#ifdef FTYS	 
	 ystart[NOATM+k+3*NSD] = fc0t[k];	 
     kfin = NOATM+k+3*NSD;
#endif
 } 

ffphi = (phi1-phi0)/(1.-phi1);
 for(k=1;k<=NSD;k++){
     phiia[k] = (phi0+ffphi*fc0a[k])/(1.+ffphi*fc0a[k]);
     phiii[k] = (phi0+ffphi*fc0i[k])/(1.+ffphi*fc0i[k]);
     phiip[k] = (phi0+ffphi*fc0p[k])/(1.+ffphi*fc0p[k]);
      mc0a[k] = fc0a[k]*RHOS*(1.-phiia[k]); 
      mc0i[k] = fc0i[k]*RHOS*(1.-phiii[k]); 
      mc0p[k] = fc0p[k]*RHOS*(1.-phiip[k]); 
	 #ifdef FTYS
     phiit[k] = (phi0+ffphi*fc0t[k])/(1.+ffphi*fc0t[k]);
      mc0t[k] = fc0t[k]*RHOS*(1.-phiit[k]); 
     #endif
 }

 #ifdef FSEDCC
 vsclr(fcc0a,rincc,fc0a,NSD);
 vsclr(fcc0i,rincc,fc0i,NSD); 
 vsclr(fcc0p,rincc,fc0p,NSD);      
#ifdef FTYS
 vsclr(fcc0t,rincc,fc0t,NSD);      
#endif

for(k=1;k<=NSD;k++){
	 ystart[NOATM+k+(3+KTY)*NSD] = fcc0a[k]/CNTI; 
	 ystart[NOATM+k+(4+KTY)*NSD] = fcc0i[k]/CNTI; 
	 ystart[NOATM+k+(5+KTY)*NSD] = fcc0p[k]/CNTI; 
     kfin = NOATM+k+(5+KTY)*NSD;
#ifdef FTYS	 
	 ystart[NOATM+k+(6+KTY)*NSD] = fcc0t[k]/CNTI; 
     kfin = NOATM+k+(6+KTY)*NSD;
#endif
 } 
 #endif

 free_dvector(mc0a,1,NSD);
 free_dvector(mc0i,1,NSD);
 free_dvector(mc0p,1,NSD);
#ifdef FTYS
 free_dvector(mc0t,1,NSD);
#endif

#endif

 printf("\n@ No. default start values : %3d\n",kfin);
 if(kfin != NEQ)
   ferrx("initstart(): # start values don't match # equations.");

if(ldrestart == 1){

fpld = fopen(fpldstr,"r");
 if(fpld == NULL){ 
    sprintf(mssg,"initstart(): Can't open restart file '%s'",fpldstr);
	ferrx(mssg);
 } else {
 	printf("\n@ This is a restart: loading '%s'\n",fpldstr);
 }

dtmp = dvector(1,NEQ);
 k = 1;
 while(rdflag != EOF){
    rdflag = fscanf(fpld,"%d %le",&ktmp,&dtmp[k]);
    if(rdflag == 2){
	  lk = k;
      
	  if(lk > NEQ)
         ferrx("initstart(): Too many restart values (>NEQ)");
      k += 1;
	} else {
	break;
	}
 }

fclose(fpld);

 if(lk < NEQ)
    ferrx("initstart(): Insufficient restart values (<NEQ)");

for(k=1;k<=NEQ;k++){
	 ystart[k] = dtmp[k];
     
 }

if(NOCT >= 4){	 
 	 
 for(k=1;k<=NB;k++)
	 tcb0[k] = ystart[k+3*NB];	

if(cntrfflag == 1){
   for(k=1;k<=NB;k++){
	   tcb0[k]        = tcb0c[k];
	   ystart[k+3*NB] = tcb0c[k];
   }
 }
 
 for(k=1;k<=NB;k++)
	 ystart[k+3*NB] /= TSCAL;	 
} 

#ifdef FSED

for(k=1;k<=NSD;k++){
	 fc0a[k] = ystart[NOATM+k]      ;
	 fc0i[k] = ystart[NOATM+k+1*NSD];
	 fc0p[k] = ystart[NOATM+k+2*NSD];
     #ifdef FTYS 	 
	 fc0t[k] = ystart[NOATM+k+3*NSD];
     #endif
 } 

for(k=1;k<=NSD;k++){
     phiia[k] = (phi0+ffphi*fc0a[k])/(1.+ffphi*fc0a[k]);
     phiii[k] = (phi0+ffphi*fc0i[k])/(1.+ffphi*fc0i[k]);
     phiip[k] = (phi0+ffphi*fc0p[k])/(1.+ffphi*fc0p[k]);
     #ifdef FTYS 	 
     phiit[k] = (phi0+ffphi*fc0t[k])/(1.+ffphi*fc0t[k]);
     #endif
 }
#endif	 
#ifdef FSEDCC 
 for(k=1;k<=NSD;k++){
	 fcc0a[k] = ystart[NOATM+k+(3+KTY)*NSD]*CNTI; 
	 fcc0i[k] = ystart[NOATM+k+(4+KTY)*NSD]*CNTI;
	 fcc0p[k] = ystart[NOATM+k+(5+KTY)*NSD]*CNTI;
     #ifdef FTYS 	 
	 fcc0t[k] = ystart[NOATM+k+(6+KTY)*NSD]*CNTI;
     #endif
 }
#endif
	 
 free_dvector(dtmp,1,NEQ);
 
 } 

for(k=1;k<=NB;k++){
	 ystart[k]      *= (1.+fdapi[1]*CNTI);
	 ystart[k+1*NB] *= (1.+fdapi[2]*CNTI);
	 ystart[k+2*NB] *= (1.+fdapi[3]*CNTI);
 }

if(NOCT >= 6){
 	
 for(k=1;k<=NB;k++){    
	 ystart[k+5*NB] *= (1.+fdapi[1]*CNTI);
 }	
} 

}

