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
#include <stdlib.h>
#include <string.h>
#include "defs.h"
#include "utils.h"

#include "common.h"

#define PVALMAX 50

void readparms(char *fparmstr)
{
 double *pval;
 int n,np=0,ffound=0,npok=0;
 char pstr[BUFSIZ],*varstr,*punit,*ntxt;
 char mssg[BUFSIZ];		
 FILE *fparm;

pval = dvector(1,PVALMAX); 

fparm = fopen(fparmstr,"r");
 if(fparm == NULL){ 
    sprintf(mssg,"readparms(): Can't open control file '%s'",fparmstr);
	ferrx(mssg);
 } 
 else{
    printf("\n@ Setting up run. Reading parameter file: '%s'\n\n",fparmstr);
 }

varstr = "RESTART";    
 npok   = 1;	        
 ntxt   = "none. Using default start values"; 
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpstr(&ldrestart,fpldstr,varstr,ffound,np,npok,pstr,ntxt);

varstr = "SVSTART";	
 npok   = 1;	        
 ntxt   = "none. Not saving restart values";  
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpstr(&svrestart,fpsvstr,varstr,ffound,np,npok,pstr,ntxt);

varstr = "EMSFILE";	
 npok   = 1;	        
 ntxt   = "none.";
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpstr(&ffflag,ffldstr,varstr,ffound,np,npok,pstr,ntxt);

varstr = "TSTART";	    
 npok   = 1;	        
 punit  = "(y)";        
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&t0,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "TFINAL";	    
 npok   = 1;	        
 punit  = "(y)";        
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&tfinal,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "CINP";       
 npok   = 1;	        
 punit  = "  (Pg C)      ";
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&cinp,varstr,ffound,np,npok,pval,punit,ntxt);
 if(ffound == 1)
    cinpflag = 1;	

varstr = "D13CIN";     
 npok   = 1;	        
 punit  = "(per mil)  "; 
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&dccinp,varstr,ffound,np,npok,pval,punit,ntxt);
 if(ffound == 1)
    rccinp = (dccinp/1.e3+1.)*RST;

varstr = "TCIN0";      
 npok   = 1;	        
 punit  = " (y)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&tcin0,varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "TCSPAN";     
 npok   = 1;	        
 punit  = "(y)";        
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&tcspan,varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "EPSLV";	    
 npok   = 1;	        
 punit  = " (-)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&epslvr,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "FCSML";	    
 npok   = 1;	        
 punit  = " (-)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&fcsml,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "KMAX";	    
 npok   = 1;	        
 punit  = "  (-)";      
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvali(&kmax,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "TSNS";	    
 npok   = 1;	        
 punit  = "  (-)";      
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvali(&tsnsflag,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "SCLIM";      
 npok   = 1;            
 punit  = " (C)";  
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&sclim,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "TEMP";       
 npok   = NB;           
 punit  = "  (C)";      
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 
 for(n=1;n<=NB;n++)
         tcb0c[n] = tcb0[n];
 	
 setpvaldv(tcb0c,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "SAL";        
 npok   = NB;           
 punit  = "   (-)";     
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvaldv(salv,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "PCO2SI";     
 npok   = 1;            
 punit  = "(ppmv)      ";  
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&pcsi,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "FDICI";      
 npok   = 1;	        
 punit  = " (%)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&fdapi[1],varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "FALKI";      
 npok   = 1;	        
 punit  = " (%)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&fdapi[2],varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "FPO4I";      
 npok   = 1;	        
 punit  = " (%)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&fdapi[3],varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "THC";        
 npok   = 1;	        
 punit  = "  (Sv)";     
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&thc0,varstr,ffound,np,npok,pval,punit,ntxt);
 if(ffound == 1){
    thc0 *= (1.e6*YTOSEC);
    thc   = thc0;
 }

varstr = "FBIOL";      
 npok   = 1;	        
 punit  = " (-)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&fepl,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "CBIOH";      
 npok   = 1;	        
 punit  = " (mol C/m2/y)";
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&eph,varstr,ffound,np,npok,pval,punit,ntxt);	
 if(ffound == 1)
    eph *= (ab[10]);

varstr = "RRAIN";      
 npok   = 1;	        
 punit  = " (-)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&rrain,varstr,ffound,np,npok,pval,punit,ntxt);	

varstr = "FSHLF";      
 npok   = 1;	        
 punit  = " (-)";       
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&fsh,varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "FINC";       
 npok   = 1;	        
 punit  = "  (mol C/y)   ";
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&finc0,varstr,ffound,np,npok,pval,punit,ntxt);
 if(ffound == 1)
    finc0 /= AOC;

varstr = "CALC";      
 npok   = 1;	       
 punit  = "  (mol/kg)    "; 
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&cac,varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "MAGN";      
 npok   = 1;	       
 punit  = "  (mol/kg)    "; 
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&mgc,varstr,ffound,np,npok,pval,punit,ntxt);

varstr = "SULF";      
 npok   = 1;	       
 punit  = "  (mol/kg)    "; 
 ntxt   = "none. Using default";              
 getparms(fparm,varstr,&ffound,&np,pval,pstr);
 	
 setpvald(&s4c,varstr,ffound,np,npok,pval,punit,ntxt);
	
 printf("\n@ Done reading parameter file: '%s'\n",fparmstr);

fclose(fparm);

 free_dvector(pval,1,PVALMAX);
	
}

void getparms(FILE *fparm,char *target,int *ffound,int *np,
              double *pval,char *pstr)
{
 int fcmmnt,fcr;
 char *ptr, buff[BUFSIZ];
 char delims[]=" ",cmmnt[]="#",cr[]="\n";
 char *result=NULL;	

 *ffound = 0;
 *np = 0;
 rewind(fparm);

while(fgets(buff,(int)(BUFSIZ),fparm)) {
    ptr    = strstr(buff,target); 	  
	fcmmnt = strncmp(buff,cmmnt,1); 
  
    if(ptr && fcmmnt != 0) {

*ffound = 1;
	  break;
    }
 }
	
 if(*ffound == 1){	

result = strtok(buff,delims); 
  result = strtok(NULL,delims); 
  while(result != NULL){ 

fcr = strncmp(result,cr,1);
	if(fcr != 0){
       strcpy(pstr,result);
       removecr(cr[0],pstr);
       *np += 1;
       pval[*np] = atof(result);
	}
    result = strtok(NULL,delims);
    
  }
 }
	
}

void setpstr(int *actflag,char *fparstr,char *varstr,int ffound,
             int np,int npok,char *pstr,char *ntxt)
{
 char mssg[BUFSIZ];

 if(ffound == 1){
   *actflag = 1;
   if(np != npok){
     sprintf(mssg,"setpstr(): %s requires %d file name(s). Check control file.",
     varstr,npok);
     ferrx(mssg);
   }
   strcpy(fparstr,pstr); 
   printf("%s %s\n",varstr,fparstr);
 } else {
     *actflag = 0;
     printf("%s: %s\n",varstr,ntxt);
 }
		
}	

void setpvald(double *parmd,char *varstr,int ffound,int np,
              int npok,double *pval,char *punit,char *ntxt)
{
 char mssg[BUFSIZ];
 
 if(ffound == 1){
    if(np != npok){
      sprintf(mssg,"setpvald(): %s requires %d value(s). Check control file.",
              varstr,npok);
      ferrx(mssg);
	}
    *parmd = pval[1]; 
	printf("%s  %s %.2e\n",varstr,punit,*parmd);
 } else {
    printf("%s: %s \n",varstr,ntxt);
 }
		
}	

void setpvali(int *parmi,char *varstr,int ffound,int np,
              int npok,double *pval,char *punit,char *ntxt)
{
 char mssg[BUFSIZ];

if(ffound == 1){
    if(np != npok){
      sprintf(mssg,"setpvald(): %s requires %d value(s). Check control file.",
               varstr,npok);
      ferrx(mssg);
	}
    *parmi = (int)(pval[1]); 
	printf("%s  %s %d\n",varstr,punit,*parmi);
 } else {
    printf("%s: %s \n",varstr,ntxt);
 }
		
}	

void setpvaldv(double *parmdv,char *varstr,int ffound,int np,
              int npok,double *pval,char *punit,char *ntxt)
{
 int n;	
 char mssg[BUFSIZ];

if(ffound == 1){
    if(np != npok){
      sprintf(mssg,"setpvaldv(): %s requires %d value(s). Check control file.",
              varstr,npok);
      ferrx(mssg);
	}
    printf("%s  %s ",varstr,punit);
    for(n=1;n<=npok;n++){
         parmdv[n] = pval[n]; 
         printf("%.2f ",parmdv[n]);
	}
    printf("\n");
 } else {
    printf("%s: %s \n",varstr,ntxt);
 }
		
}	

void removecr(char c, char *str)
{
 int i=0;
 int len = strlen(str)+1;

 for(i=0;i<len;i++)
 {
 if(str[i] == c)
    strncpy(&str[i],&str[i+1],len-i);
 }

}

