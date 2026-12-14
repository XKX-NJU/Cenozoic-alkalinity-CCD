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
#include <math.h>
#include "defs.h"
#include "utils.h"

#define NK1  1 
#define NK2  2 
#define NKB  3 
#define NKW  4 
#define NKC  5 
#define NKA  6 
#define NTK (6) 

void fcsys(double *co2, double *pco2, double *co3,double *h,
           double *ph,double *kh,double *o2sat,double dic,double alk,
           double hgss,double tc,double sal,double prs,double cacl,
           double mgcl,double s4cl)
{
 int i,nmab=5;
 double khx,k1,k2,kb,kw,o2x,bor,tk,**mab;
 
 double hx,boh4g,fg,calkg,gam,tmp;

 mab = dmatrix(1,nmab,1,NTK);	
	 
 tk    = tc + TKLV;	
 bor   = (BORT*(sal/35.))*1.e-6;  

 hx    = hgss;

khx  = fkh(tk,sal);
 k1   = fk1(tk,sal);
 k2   = fk2(tk,sal);
 kb   = fkb(tk,sal);
 kw   = fkw(tk,sal);

o2x  = fo2(tk,sal);	 

if(prs > 0.0){
   getpcoeff(mab);
   k1 *= fpcorrk(tk,prs,mab,NK1);
   k2 *= fpcorrk(tk,prs,mab,NK2);
   kb *= fpcorrk(tk,prs,mab,NKB);
   kw *= fpcorrk(tk,prs,mab,NKW);

}

#define UPRINTCS

#ifdef PRINTCS
 double kspc,kspa;
 kspfun(&kspc,&kspa,tc,sal,prs,CAM,MGM,S4M);	
 printf("\n%f %f %f rc sal prs\n",tc,sal,prs);	 
 printf("\n%20.15e  k1\n",k1);	 
 printf(  "%20.15e  k2\n",k2);	 
 printf("%20.15e  kspc\n",kspc);	 
 printf("%20.15e  kspa\n",kspa);
#endif	

#define KEPS (1.e-12)
 if(fabs((cacl-CAM)/CAM) > KEPS || fabs((mgcl-MGM)/MGM) > KEPS ||
    fabs((s4cl-S4M)/S4M) > KEPS){
   k1 += fdelk1(k1,cacl,mgcl,s4cl);
   k2 += fdelk2(k2,cacl,mgcl,s4cl);
 }

for(i=1;i<=HIMAX;i++){
   hgss  = hx;
   boh4g = bor*kb/(hgss + kb);
   fg    = -boh4g-(kw/hgss)+hgss;
   calkg = alk + fg;
   gam   = dic/calkg;
   tmp   = (1.-gam)*(1.-gam)*k1*k1-4.*k1*k2*(1.-2.*gam);
   hx    = 0.5*((gam-1.)*k1 + sqrt(tmp));	
   if((fabs(hx-hgss)) <= hgss*HCONV){
#ifdef PRINTCS	 
     printf("\n %d i\n",i);
#endif	   
     break;
   } 
   if(i == HIMAX){ 
	 fprintf(stderr,"\n[H+] = %e",hx);  
     fprintf(stderr,"\n[H+] iteration did not converge after %d steps",HIMAX);
     if(hx < 0.0)
	   fprintf(stderr,"\n[H+] < 0. Your ALK/DIC ratio may be too high");  
	 ferrwrt("csys(): check CO2 system input");  
   }
 }

 *co2   =  dic/(1.+k1/hx+k1*k2/hx/hx);
 *pco2  = *co2*1.e6/khx;
 *co3   =  dic/(1+hx/k2+hx*hx/k1/k2);
 *h     =  hx;
 *ph    = -log10(hx);
 *kh    =  khx;
 *o2sat =  o2x;

#ifdef PRINTCS

printf("%20.15e  kh\n",khx);	 
 printf("%20.15e  k1\n",k1);	 
 printf("%20.15e  k2\n",k2);	 
 printf("%20.15e  kb\n",kb);	 
 printf("%20.15e  kw\n",kw);
 kspfun(&kspc,&kspa,tc,sal,prs,cacl,mgcl,s4cl);	
 printf("%20.15e  kspc\n",kspc);	 
 printf("%20.15e  kspa\n",kspa);
 printf("%20.15e  O2  \n",o2x);	 
	 exit(0);
#endif

 free_dmatrix(mab,1,nmab,1,NTK);	
	 
}

void kspfun(double *kspc,double *kspa,double tc,double sal,
            double prs,double cacl,double mgcl,double s4cl)
{
 int nmab=5;
 double tk,**mab;	 

 mab = dmatrix(1,nmab,1,NTK);	
	 
 tk    = tc + TKLV;	

*kspc = fkspc(tk,sal);
 *kspa = fkspa(tk,sal);

if(prs > 0.0){
   getpcoeff(mab);
   *kspc *= fpcorrk(tk,prs,mab,NKC);
   *kspa *= fpcorrk(tk,prs,mab,NKA);
 }

if(fabs((cacl-CAM)/CAM) > KEPS || fabs((mgcl-MGM)/MGM) > KEPS ||
    fabs((s4cl-S4M)/S4M) > KEPS){
#ifdef KCORR18 
   *kspc += fdelksp(*kspc,cacl,mgcl,s4cl);
   *kspa += fdelksp(*kspa,cacl,mgcl,s4cl);
#else	 
   *kspc *= (1.-ALPKC*(MGM/CAM-mgcl/cacl));
#endif	 
 }
   
 free_dmatrix(mab,1,nmab,1,NTK);
	
}	 

double fkh(double tk, double sal)
{

double kh,tmp;
	
 tmp  = 9345.17/tk - 60.2409 + 23.3585*log(tk/100.);
 tmp += sal*(0.023517-0.00023656*tk+0.0047036e-4*tk*tk);

 kh = exp(tmp);
 return(kh);
	
}   

double fk1(double tk, double sal)
{

double k1,tmp;
	
 tmp  = 3633.86/tk - 61.2172 + 9.6777*log(tk) - 0.011555*sal;
 tmp += 0.0001152*sal*sal;
 k1   = pow(10.0,-tmp);
       
 return(k1);

}  

double fk2(double tk, double sal)
{    

double k2,tmp;

 tmp  = 471.78/tk + 25.9290 - 3.16967*log(tk) - 0.01781*sal;
 tmp += 0.0001122*sal*sal;
 k2   = pow(10.0,-tmp);
	
 return(k2);

}

double fkb(double tk, double sal)
{

double kb,tmp1,tmp2,tmp3,tmp4;
	
   tmp1  = -8966.90-2890.53*sqrt(sal)-77.942*sal;
   tmp1 +=  1.728*pow(sal,1.5)-0.0996*sal*sal;
   tmp2  =  148.0248+137.1942*sqrt(sal)+1.62142*sal;
   tmp3  = -24.4344-25.085*sqrt(sal)-0.2474*sal;
   tmp3 *= log(tk);

   tmp4  = tmp1/tk + tmp2 + tmp3 + 0.053105*sqrt(sal)*tk; 

   kb = exp(tmp4);

   return(kb);	

}   

double fkw(double tk, double sal)
{

double kw,tmp1,tmp2;

   tmp1  = -13847.26/tk + 148.96502 - 23.6521*log(tk);
   tmp2  =  118.67/tk - 5.977 + 1.0495*log(tk);
   tmp2 *=  sqrt(sal);
   tmp1 +=  tmp2 - 0.01615*sal;
	
   kw  = exp(tmp1); 
               
   return(kw);

} 

double fkspc(double tk, double sal)
{

double kspc,tmp;

   tmp  = -171.9065-0.077993*tk+2839.319/tk+71.595*log10(tk);
   tmp += (-0.77712+0.0028426*tk+178.34/tk)*sqrt(sal);
   tmp += -0.07711*sal+0.0041249*pow(sal,1.5);

   kspc = pow(10.,tmp);

   return(kspc);  
       
}   

double fkspa(double tk, double sal)
{

double kspa,tmp;

   tmp  = -171.945-0.077993*tk+2903.293/tk+71.595*log10(tk);
   tmp += (-0.068393+0.0017276*tk+88.135/tk)*sqrt(sal);
   tmp += -0.10018*sal+0.0059415*pow(sal,1.5);

   kspa = pow(10.,tmp);

   return(kspa);  
       
}      

double fo2(double tk, double sal)
{

double o2,tmp1,tmp2,tk1;

 tk1   = (tk/100.);

tmp1  = -173.4292+249.6339*100./tk+143.3483*log(tk1);
 tmp1 += -21.8492*(tk/100.);
 tmp2  = sal*(-0.033096+0.014259*tk1-0.0017000*tk1*tk1);
	
 o2  = exp(tmp1+tmp2)/22.4; 

 return(o2);
	
}   

void getpcoeff(double **mab)
{
 int n;
               
 double	
  a0[NTK+1] = {0,-25.50 ,-15.82 ,-29.48 ,-25.60  ,-48.76,-46.00  },
  a1[NTK+1] = {0, 0.1271,-0.0219, 0.1622, 0.2324 , 0.5304, 0.5304},
  a2[NTK+1] = {0, 0.0   , 0.0   ,-2.608 ,-3.6246 , 0.0   , 0.0   },
  b0[NTK+1] = {0,-3.08  , 1.13  ,-2.84  ,-5.13   ,-11.76 ,-11.76 },                    
  b1[NTK+1] = {0, 0.0877,-0.1475, 0.0   , 0.0794 , 0.3692, 0.3692};

for(n=1;n<=NTK;n++){
  mab[1][n] = a0[n];
  mab[2][n] = a1[n];
  mab[3][n] = a2[n]*1.e-3;
  mab[4][n] = b0[n]*1.e-3;
  mab[5][n] = b1[n]*1.e-3;
 }
	
}

#define RGP (83.131)

double fpcorrk(double tk,double prs,double **mab, int n)
{
 double pcorrk,tc,deltav,deltak,lnkpok0;

tc = tk - TKLV;
 deltav   = mab[1][n] + mab[2][n]*tc + mab[3][n]*tc*tc;
 deltak   = mab[4][n] + mab[5][n]*tc;  
 lnkpok0  = -(deltav/(RGP*tk))*prs; 
 lnkpok0 += (0.5*deltak/(RGP*tk))*prs*prs;
 
 pcorrk = exp(lnkpok0); 

 return(pcorrk); 
	
} 

double fdelk1(double k1,double cacl,double mgcl,double s4cl)
{
 double delk1,sk1ca,sk1mg,sk1s4,delk1ca,delk1mg,delk1s4;

#ifdef KCORR18	
 sk1ca =   5.e-3;
 sk1mg =  17.e-3;
 sk1s4 = 208.e-3;
#else	
 sk1ca =  33.73e-3;
 sk1mg = 155.00e-3;
 sk1s4 =   0.0;
#endif	

delk1ca = sk1ca*k1*(cacl/CAM-1.);
 delk1mg = sk1mg*k1*(mgcl/MGM-1.);
 delk1s4 = sk1s4*k1*(s4cl/S4M-1.);
	
 delk1   = delk1ca+delk1mg+delk1s4;
		
 return(delk1);
}

double fdelk2(double k2,double cacl,double mgcl,double s4cl)
{
 double delk2,sk2ca,sk2mg,sk2s4,delk2ca,delk2mg,delk2s4;

#ifdef KCORR18		
 sk2ca = 157.e-3;
 sk2mg = 420.e-3;
 sk2s4 = 176.e-3;
#else	
 sk2ca =  38.85e-3;
 sk2mg = 442.00e-3;
 sk2s4 =   0.00;
#endif

delk2ca = sk2ca*k2*(cacl/CAM-1.);
 delk2mg = sk2mg*k2*(mgcl/MGM-1.);
 delk2s4 = sk2s4*k2*(s4cl/S4M-1.);
	
 delk2   = delk2ca+delk2mg+delk2s4;
		
 return(delk2);
}

double fdelksp(double ksp,double cacl,double mgcl,double s4cl)
{
 double delksp,skspca,skspmg,sksps4,delkspca,delkspmg,delksps4;

skspca = 185.e-3;
 skspmg = 518.e-3;
 sksps4 = 106.e-3;

delkspca = skspca*ksp*(cacl/CAM-1.);
 delkspmg = skspmg*ksp*(mgcl/MGM-1.);
 delksps4 = sksps4*ksp*(s4cl/S4M-1.);
	
 delksp   = delkspca+delkspmg+delksps4;
		
 return(delksp);
}

void falpha(double *alpdb,double *alpdg,double *alpcb, 
            double *alpu,double *tcb, int *kksv, int ntsl)
{

int k,kk;
 double tkb,epsdb,epsdg,epscb;
#ifndef MOOK 	
 double epsbg,epscg; 
#endif		
	
 for(k=1;k<=ntsl;k++){
   kk    = kksv[k];
   tkb   = tcb[kk] + TKLV;
#ifdef MOOK	
   epsdb = -9866./tkb + 24.12;
   epsdg =  -373./tkb +  0.19;
   epscb =  -867./tkb +  2.52;
#else 
   epsbg =  -0.114*tcb[kk] + 10.78;
   epsdg =  0.0049*tcb[kk] -  1.31;
   epscg =  -0.052*tcb[kk] +  7.22;
   epsdb = (epsdg-epsbg)/(1.+epsbg/1.e3);
   epscb = (epscg-epsbg)/(1.+epsbg/1.e3);	 
#endif	 
   alpdb[kk] = epsdb/1.e3+1.;
   alpdg[kk] = epsdg/1.e3+1.;
   alpcb[kk] = epscb/1.e3+1.;
 }

#ifdef MOOK	
 *alpu = 0.9995;
#else 
 *alpu = 0.9991;
#endif		
		
}   

