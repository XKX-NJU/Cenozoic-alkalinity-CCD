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

void nrerror(char error_text[]);
int      *ivector(long nl, long nh);
double   *dvector(long nl, long nh);
double  **dmatrix(long nrl, long nrh, long ncl, long nch);
int     **imatrix(long nrl, long nrh, long ncl, long nch);
double ***d3tensor(long nrl, long nrh, long ncl, long nch, long ndl, 
                   long ndh);

void free_ivector(int *v, long nl, long nh);
void free_dvector(double *v, long nl, long nh);
void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch);
void free_imatrix(int **m,long nrl,long nrh,long ncl,long nch);
void free_d3tensor(double ***t, long nrl, long nrh, long ncl, long nch,
	long ndl, long ndh);

void ferrx(char error_text[]);

void fwarn(char warn_text[]);

void vsclr(double *w,double s,double *u,int n);

void vvdot(double *s,double *u,double *v,int n);

double vsumlh(double *u,int n,int nl,int nh);

double msumlh(double **m,int krmax,int k,int n,int nl,int nh);

void vvsum(double *w,double *u,double *v,int n);

void vvsub(double *w,double *u,double *v,int n);

void vvelm(double *w,double *u,double *v, int n);

void vdelm(double *w,double *u,double *v, int n);

void fsetiv(int *iv,int k,int n);

void fsetv(double *u,double x,int n);

void fvec2arr(double **m,double *x,double *y,int n);

void dfind(int *indxv,double *u,int n,int opr, double z, 
           double mz);

int fminv(double *u,int n,int ordflag);

double finterp(double x,double *xv,double *yv,int n,int errflag);
