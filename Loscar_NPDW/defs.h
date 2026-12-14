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

#define VLOSCAR "2.0.4.3" 
#define VMONTH     (9)    
#define VYEAR   (2018)    

#define XDBG (88.88)
#define CNTI (0.01)
#define LOG2 (0.693147180559945)
#define DEPS (1.e-9)

#define CSCAL (1.0)   
#define MAXSTP 100000 

#ifdef FTYS 

#define NOC    (4)    
 #define NB    (13)    
 #define NLS    (4)    
#define KTY     (1)    
#else       
 #define NOC    (3)    
 #define NB    (10)    
 #define NLS    (3)    
 #define KTY    (0)    
#endif
#define KOC    (NOC+KTY)
#define NOCT   (6)    
#define NCATM  (1)    
#define NCCATM (1)    
#define NHS    (1)    
#define NTS    (NLS+NHS)  
#define NOATM  (NOCT*NB+NCATM+NCCATM)

#define FSED
#ifdef FSED
 #define NSD (13)   
#else
 #define NSD  (0) 
#endif
#define FCCD (0.10) 

#define FSEDCC 
#ifdef FSEDCC
 #define NSDCC (NSD)
#else
 #define NSDCC  (0) 
#endif
#define WRTSEDCCU 

#define NEQ  (NOCT*NB+NCATM+NCCATM+NOC*NSD+NOC*NSDCC)

#define VOC (1.2918235e18)    
#define AOC      (3.49e14)    
#define HAV      (VOC/AOC)    
#define RHO      (1.025e3)    
#define RHOS      (2.50e3)    
#define SALOCN     (34.72)    

#define YTOSEC    (3600.*24.*365.) 
#define MMTOM     (1.e-3)          
#define PPMTOMMSQ (2.2e15/12./AOC) 
#define MTOKGCACR      (100./1.e3) 

#define REDPC    (1./130.) 
#define REDNC   (15./130.) 
#define REDO2C (165./130.) 

#define TKLV  (273.15) 
#define HGUESS (1.e-8) 
#define HIMAX     (50) 
#define HCONV  (1.e-4) 
#define NCSWRT     (5) 
#define HALK2DIC (1.6) 
#define BORT   (432.5) 

#define KCORR18  	
#define CAM (10.3e-3)  
#define MGM (53.0e-3)  
#define S4M (28.2e-3)  
#define ALPKC (0.0833) 

#define NEMSMAX (100000)

#define TAUS   (20.)
#define TAUI  (200.)
#define TAUD (1000.)

#define TSCAL  (10.)

#define MMPO4H
#define PMMK (0.10e-3) 
#define PMM0 (0.10e-3)
#define PMMV (1.+PMM0/PMMK)

#define KMMOX (0.001) 

#define RST (0.011) 
#define MOOK   

#define SMALLER 1 
#define SMALLEQ 2 
#define EQUAL   3 
#define LARGEQ  4 
#define LARGER  5 

#define MZBH  (1.e2)   
#define MZOM   (1.0)   
#define MZER (1.e-4)   

extern double g_model_time;

void fcsys(double *co2, double *pco2, double *co3,double *h,
           double *ph,double *kh,double *o2sat,double dic,double alk,
           double hgss,double tc,double sal,double prs,double cacl,
           double mgcl,double s4cl);
void kspfun(double *kspc,double *kspa,double tc,double sal,
            double prs,double cacl,double mgcl,double s4cl);
double fkh(double tk, double sal);
double fk1(double tk, double sal);
double fk2(double tk, double sal);
double fkb(double tk, double sal);
double fkw(double tk, double sal);
double fkspc(double tk, double sal);
double fkspa(double tk, double sal);
double fo2(double tk, double sal);
void getpcoeff(double **mab);
double fpcorrk(double tk,double prs,double **mab, int n);
double fdelk1(double k1,double cacl,double mgcl,double s4cl);
double fdelk2(double k2,double cacl,double mgcl,double s4cl);
double fdelksp(double ksp,double cacl,double mgcl,double s4cl);
void falpha(double *alpdb,double *alpdg,double *alpcb, 
            double *alpu,double *tcb, int *kksv, int ntsl);

void reademiss();

void initfree(int flag);

void initstart();

void derivs(double t,double *y, double *yp);
void jacobn(double x,double *y,double *dfdx,double **dfdy,
            int n);
void ferrwrt(char error_text[]);

void ludcmp(double **a,int n,int *indx,double *d);
void lubksb(double **a,int n,int *indx,double *b); 

void readparms(char *fparmstr);
void getparms(FILE *fparm,char *target,int *ffound,int *np,
              double *pval,char *pstr);
void setpstr(int *actflag,char *fparstr,char *varstr,int ffound,
             int np,int npok,char *pstr,char *ntxt);
void setpvald(double *parmd,char *varstr,int ffound,int np,
              int npok,double *pval,char *punit,char *ntxt);
void setpvali(int *parmi,char *varstr,int ffound,int np,
              int npok,double *pval,char *punit,char *ntxt);
void setpvaldv(double *parmdv,char *varstr,int ffound,int np,
              int npok,double *pval,char *punit,char *ntxt);
void removecr(char c, char *str);

void odeint(double *ystart,int nvar,double x1, double x2, 
     double eps,double h1,double hmin,int *nok,
     int *nbad,void (*derivs)(double,double *,double *),void (*stiff)());
void stiff(double *y,double *dydx,int n,double *x,double htry,
     double eps,double *yscal,double *hdid,double *hnext,
     void (*derivs)(double,double *,double *)); 

extern int fconv1;      
extern int fconv2;      
extern double t_trans_start; 
extern double t_trans_end;   
char *getfcstr(int n);
void thmfun(double *y, double *yp, 
            int fconv1, int fconv2, double thc, 
            double trans_factor,
            double tsol, double ttol, double *mvl,
            double *mhdl, double *vb, double ga, double ta,
            double gi, double ti);

void writedat(double *tmv,double **yy,int lt,double *tcb0,
              double **spm,double cacl,double mgcl,double s4cl,
              double *dsv,double *zv,int nz,
              int svrestart,char *fpsvstr);
char *getocnstr(int n);
char *getco2str(int n);

