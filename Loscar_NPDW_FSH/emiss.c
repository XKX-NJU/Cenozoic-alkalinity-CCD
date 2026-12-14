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
#include "defs.h"
#include "utils.h"

#include "common.h"

void reademiss()
{
 double *tmp1,*tmp2;
 int i=1,rdflag=0;
 char mssg[BUFSIZ];	

 FILE *fpems;

 ltem = 0;
 tmp1 = dvector(1,NEMSMAX);
 tmp2 = dvector(1,NEMSMAX);

fpems = fopen(ffldstr,"r");
 if(fpems == NULL){ 
    sprintf(mssg,"reademiss(): Can't open emission file '%s'",ffldstr);
	ferrx(mssg);
 } 

while(rdflag != EOF){
    rdflag = fscanf(fpems,"%le %le",&tmp1[i],&tmp2[i]);
    if(rdflag == 1)
         ferrx("reademiss(): Emission file: #values/line read = 1. need 2.");		 
    if(rdflag  > 2)
         ferrx("reademiss(): Emission file: #values/line read > 2. need 2.");		 
    if(rdflag == 2){
	  ltem = i;
      
	  if(ltem > NEMSMAX)
         ferrx("reademiss(): Too many emission values. Increase NEMSMAX?");
      i += 1;
	} else {  
		 
	     break;
	}
 }

fclose(fpems);

 if(ltem == 0)
    ferrx("reademiss(): No. of emission values = 0?");

tems  = dvector(1,ltem);
 yems  = dvector(1,ltem);

for(i=1;i<=ltem;i++){
	 tems[i] = tmp1[i];
	 yems[i] = tmp2[i];
     
 }
	
 free_dvector(tmp1,1,NEMSMAX);
 free_dvector(tmp2,1,NEMSMAX);
	
}

