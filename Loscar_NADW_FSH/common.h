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

int kmax,kount;         
double epslvr;          
double *tmv,**yy,dxsav, 
       h1slv,hminslv;   

int *kkv,*kiv,ldrestart,svrestart,ffflag,tsnsflag,ltem,cntrfflag,
    fconv,cinpflag;
double *vb,*ab,*hb,thc0,thc,t0,tfinal,*ystart,*mxv,*mhd,thbra,thbri,
       fepl,rrain,nuwd,frei,eph,*gp,*hgssv,*salv,*prsv,**spm,cac,mgc,s4c,
       fvc0,finc0,fkrg,pcsi,ncc,nsi,fcsml,*tems,*yems,*tcb0,*tcb0c,
       *fdapi,rincc,rvccc,rkrgcc,tso,tto,epscorg,cinp,dccinp,rccinp,
       tcin0,tcspan,sclim,rksp;

char fpldstr[BUFSIZ],fpsvstr[BUFSIZ],ffldstr[BUFSIZ];

#ifdef FSED
int *klid,*nlid;
double ncsd,kssd,*asva,*asvi,*asvp,phi0,phi1,hsl,fsh,
       *fc0a,*fc0i,*fc0p,frrf,*phiia,*phiii,*phiip;
 #ifdef FTYS
 int *klidt;
 double nsht,*asvt,*fc0t,*phiit;
 #endif
 #ifdef FSEDCC 
 double *fcc0a,*fcc0i,*fcc0p;
  #ifdef FTYS
   double *fcc0t;
  #endif 
 #endif 
#endif 

int nz;
double *dsv,*zv;

