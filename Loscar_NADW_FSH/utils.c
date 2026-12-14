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
#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

#include "utils.h"

#define NR_END 1
#define FREE_ARG char*

void nrerror(char error_text[])

{
    fflush(stdout);
    fflush(stderr);	
	fprintf(stderr,"NR run-time error...\n");
	fprintf(stderr,"%s\n",error_text);
	fprintf(stderr,"...now exiting to system...\n");
	exit(1);
}

int *ivector(long nl, long nh)

{
	int *v;
	
    v=(int *)malloc((size_t) ((nh-nl+1+NR_END)*sizeof(int)));
	if (!v) nrerror("allocation failure in ivector()");
	return v-nl+NR_END;
}

double *dvector(long nl, long nh)

{
	double *v;

	v=(double *)malloc((size_t) ((nh-nl+1+NR_END)*sizeof(double)));
	if (!v) nrerror("allocation failure in dvector()");
	return v-nl+NR_END;
}

double **dmatrix(long nrl, long nrh, long ncl, long nch)

{
	long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
	double **m;

m=(double **) malloc((size_t)((nrow+NR_END)*sizeof(double*)));
	if (!m) nrerror("allocation failure 1 in matrix()");
	m += NR_END;
	m -= nrl;

m[nrl]=(double *) malloc((size_t)((nrow*ncol+NR_END)*sizeof(double)));
	if (!m[nrl]) nrerror("allocation failure 2 in matrix()");
	m[nrl] += NR_END;
	m[nrl] -= ncl;

	for(i=nrl+1;i<=nrh;i++) m[i]=m[i-1]+ncol;

return m;
}

int **imatrix(long nrl, long nrh, long ncl, long nch)

{
	long i, nrow=nrh-nrl+1,ncol=nch-ncl+1;
	int **m;

m=(int **) malloc((size_t)((nrow+NR_END)*sizeof(int*)));
	if (!m) nrerror("allocation failure 1 in matrix()");
	m += NR_END;
	m -= nrl;

m[nrl]=(int *) malloc((size_t)((nrow*ncol+NR_END)*sizeof(int)));
	if (!m[nrl]) nrerror("allocation failure 2 in matrix()");
	m[nrl] += NR_END;
	m[nrl] -= ncl;

	for(i=nrl+1;i<=nrh;i++) m[i]=m[i-1]+ncol;

return m;
}

double ***d3tensor(long nrl, long nrh, long ncl, long nch, long ndl, 
                   long ndh)

{
	long i,j,nrow=nrh-nrl+1,ncol=nch-ncl+1,ndep=ndh-ndl+1;
	double ***t;

t=(double ***) malloc((size_t)((nrow+NR_END)*sizeof(double**)));
	if (!t) nrerror("allocation failure 1 in f3tensor()");
	t += NR_END;
	t -= nrl;

t[nrl]=(double **) malloc((size_t)((nrow*ncol+NR_END)*sizeof(double*)));
	if (!t[nrl]) nrerror("allocation failure 2 in f3tensor()");
	t[nrl] += NR_END;
	t[nrl] -= ncl;

t[nrl][ncl]=(double *) malloc((size_t)((nrow*ncol*ndep+NR_END)*sizeof(double)));
	if (!t[nrl][ncl]) nrerror("allocation failure 3 in f3tensor()");
	t[nrl][ncl] += NR_END;
	t[nrl][ncl] -= ndl;

	for(j=ncl+1;j<=nch;j++) t[nrl][j]=t[nrl][j-1]+ndep;
	for(i=nrl+1;i<=nrh;i++) {
		t[i]=t[i-1]+ncol;
		t[i][ncl]=t[i-1][ncl]+ncol*ndep;
		for(j=ncl+1;j<=nch;j++) t[i][j]=t[i][j-1]+ndep;
	}

return t;
}

void free_ivector(int *v, long nl, long nh)

{
	free((FREE_ARG) (v+nl-NR_END));
	if(nh < nl) nrerror("free_ivector(): nh < nl");
}

void free_dvector(double *v, long nl, long nh)

{
	free((FREE_ARG) (v+nl-NR_END));
	if(nh < nl) nrerror("free_dvector(): nh < nl");
}

void free_dmatrix(double **m, long nrl, long nrh, long ncl, long nch)

{
	free((FREE_ARG) (m[nrl]+ncl-NR_END));
	free((FREE_ARG) (m+nrl-NR_END));
	if(nrh < nrl) nrerror("free_dmatrix(): nrh < nrl");
	if(nch < ncl) nrerror("free_dmatrix(): nch < ncl");	
}

void free_imatrix(int **m,long nrl,long nrh,long ncl,long nch)

{
	free((FREE_ARG) (m[nrl]+ncl-NR_END));
	free((FREE_ARG) (m+nrl-NR_END));
	if(nrh < nrl) nrerror("free_imatrix(): nrh < nrl");
	if(nch < ncl) nrerror("free_imatrix(): nch < ncl");	
}

void free_d3tensor(double ***t, long nrl, long nrh, long ncl, long nch,
	long ndl, long ndh)

{
	free((FREE_ARG) (t[nrl][ncl]+ndl-NR_END));
	free((FREE_ARG) (t[nrl]+ncl-NR_END));
	free((FREE_ARG) (t+nrl-NR_END));
	if(nrh < nrl) nrerror("free_d3tensor(): nrh < nrl");
	if(nch < ncl) nrerror("free_d3tensor(): nch < ncl");	
	if(ndh < ndl) nrerror("free_d3tensor(): ndh < ndl");	
}

void ferrx(char error_text[])
 {
    fflush(stdout);
    fflush(stderr);	 
	fprintf(stderr,"\n");
	fprintf(stderr,"@ ======================== Error.\n");
	fprintf(stderr,"%s\n",error_text);
	fprintf(stderr,"@ ====================== Exiting.\n");
	fprintf(stderr,"  Morituri te salutant!\n");
	exit(1);
 }

void fwarn(char warn_text[])
 {
    fflush(stdout);
    fflush(stderr);
	fprintf(stderr,"\n");
	fprintf(stderr,"@ ======================== Warning.\n");
	fprintf(stderr,"%s\n",warn_text);
	fprintf(stderr,"@ ===================== Continuing.\n");
    fprintf(stderr,"  Cogito ergo sum.\n");	
    fflush(stderr);
 }

void vsclr(double *w,double s,double *u,int n)
 {
  int i;
 
  for(i=1;i<=n;i++)
    w[i] = s*u[i];
 }

void vvdot(double *s,double *u,double *v,int n)
 {
  int i;

  *s = 0.;
  for(i=1;i<=n;i++)
    *s += u[i]*v[i];
 }

double vsumlh(double *u,int n,int nl,int nh)
 {
  int i;
  double s;

  if(nh > n)
     ferrx("vsumlh(): nh exceeds vector length n.");
	 
  s = 0.;
  for(i=nl;i<=nh;i++)
    s += u[i];

  return(s);	 
 }

double msumlh(double **m,int krmax,int k,int n,int nl,int nh)
 {
 	 
  int i;
  double s;

  if(k > krmax)
     ferrx("msumlh(): k exceeds matrix row length krmax.");
  if(nh > n)
     ferrx("msumlh(): nh exceeds matrix column length n.");
	 
  s = 0.;
  for(i=nl;i<=nh;i++)
    s += m[k][i];

  return(s);	 	 
 }

void vvsum(double *w,double *u,double *v,int n)
 {
  int i;

  for(i=1;i<=n;i++)
    w[i] = u[i] + v[i];
 }

void vvsub(double *w,double *u,double *v,int n)
 {
  int i;

  for(i=1;i<=n;i++)
    w[i] = u[i] - v[i];
 }

void vvelm(double *w,double *u,double *v, int n)
 {
  int i;

  for(i=1;i<=n;i++)
    w[i] = u[i]*v[i];
 }

void vdelm(double *w,double *u,double *v, int n)
 {
  int i;

  for(i=1;i<=n;i++)
    w[i] = u[i]/v[i];
 }

void fsetiv(int *iv,int k,int n)
 {
  int i;

  for(i=1;i<=n;i++)
    iv[i] = k;
 }

void fsetv(double *u,double x,int n)
 {
  int i;

  for(i=1;i<=n;i++)
    u[i] = x;
 }

void fvec2arr(double **m,double *x,double *y,int n)
 {
  int i;

  for(i=1;i<=n;i++){
       m[i][1] = x[i];
       m[i][2] = y[i];
  }		
 } 

#define DBEPS DBL_EPSILON

void dfind(int *indxv,double *u,int n,int opr,double z, double mz)
 {
  int i;

  if( (double)(mz) <= (double)(0.0) )
     ferrx("dfind(): set mz > 0.0");
		 
  switch(opr){
     
	 case 1:
      for(i=1;i<=n;i++){
          if( ((u[i]-z)/mz) < -DBEPS ) 
			            indxv[i] = i;
          else          indxv[i] = 0;
	  }
      break;		    
     
	 case 2:
      for(i=1;i<=n;i++){ 
          if( ((u[i]-z)/mz) < -DBEPS || (fabs((u[i]-z)/mz)) <= DBEPS )
			            indxv[i] = i;
          else          indxv[i] = 0;
	  }
      break;		    
     
	 case 3:
      for(i=1;i<=n;i++){
          if( (fabs((u[i]-z)/mz)) <= DBEPS )
			            indxv[i] = i;
          else          indxv[i] = 0;
	  }
      break;		    
     
	 case 4:
      for(i=1;i<=n;i++){
          if( ((u[i]-z)/mz) > DBEPS || (fabs((u[i]-z)/mz)) <= DBEPS )
                        indxv[i] = i;
          else          indxv[i] = 0;
	  }
      break;		    
     
	 case 5:
      for(i=1;i<=n;i++){
          if( ((u[i]-z)/mz) > DBEPS ) 
			            indxv[i] = i;
          else          indxv[i] = 0;
	  }
      break;		    
     
	 default:	
	  printf("\ndfind(): Operator not defined\n");
      for(i=1;i<=n;i++) indxv[i] = 0;
	  break;		  
  }
 }

int fminv(double *u,int n,int ordflag)
 {
  int i,imin;
  double umin;

if(ordflag == 1){
    imin =   1;
    umin = u[1];

    for(i=2;i<=n;i++){
        if((double)(u[i]) < (double)(umin)){ 
           imin =   i;
           umin = u[i];
	    }
    }
  }

if(ordflag == 2){
    imin =   n;
    umin = u[n];

    for(i=n-1;i>=1;i--){
        if((double)(u[i]) < (double)(umin)){ 
		   imin =   i;
		   umin = u[i];
	    }
    }
  }
	 
  return(imin);

 }

double finterp(double x,double *xv,double *yv,int n,int errflag)
 {
  int i,k=0;
  double dx,b,y;	

  if( (fabs(x-xv[1])) <= DBEPS )
       return(yv[1]);	
  if( (fabs(x-xv[n])) <= DBEPS )
       return(yv[n]);
	 
  if(x > xv[1] && x < xv[n]){
    for(i=1;i<=n;i++){
        if( (fabs(xv[i]-x)) <= DBEPS )
			return(yv[i]); 
        if(xv[i] >  x){
			k = i-1;
            break;
		}
	}
	dx = x - xv[k];
	b  = (yv[k+1]-yv[k])/(xv[k+1]-xv[k]);
    y  = yv[k] + b*dx;
    return(y);	  
  }

  if(x < xv[1] || x > xv[n]){
   if(errflag == 0)
     return(0.0);
   if(errflag == 1)
     ferrx("finterp(): Input x is out of bounds");
   if(errflag == 2){
	   if(x < xv[1])
		   return(yv[1]);
	   if(x > xv[n])
		   return(yv[n]);
   }
  }
   return(0.0);

 }
#undef DBEPS

