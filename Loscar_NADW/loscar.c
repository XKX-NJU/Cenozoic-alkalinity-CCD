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
#include "defs.h"
#include "utils.h"

#include "common.h"

int main(int argc, char **argv)
{
 int nok,nbad,lt;

clock_t tick_start, tick_end;
 double wall_time;

initfree(1);

if(argc == 2){
    cntrfflag = 1;
    readparms(argv[1]);
 }
 else{
    cntrfflag = 0;
    printf("\n@ Setting up run. Using default parameters\n");
 }

initfree(2);

if(ffflag == 1){
   printf("\n@ Loading emissions: '%s'\n",ffldstr);
   reademiss();
 }
 else{
   printf("\n@ Emissions loaded: none\n");
 }	

initstart();

initfree(3);

printf("\n@ Starting integration");
 printf("[tstart tfinal]=[%.2e %.2e]\n",t0,tfinal);
 printf("  Dum spiro spero.\n");		
 tick_start = clock(); 
	
 odeint(ystart,NEQ,t0,tfinal,epslvr,h1slv,hminslv,&nok,&nbad,derivs,stiff);

 printf("\n@ Done integrating\n");
 printf("  Alea iacta est.\n");		
 tick_end  = clock(); 
 wall_time = (double)(tick_end-tick_start)/CLOCKS_PER_SEC;
 printf("\n@ Wallclock Time = %f sec \n",wall_time);

printf("\n@ Step Info:\n");
 printf("     %6d steps OK\n",nok);
 printf("     %6d steps FIXED\n",nbad);
 printf("     %6d steps TOTAL\n",nok+nbad);
 printf("  kmax=%d, kount=%d\n\n",kmax,kount);
 if(kount < 2)
    ferrwrt("main(): kount < 2. increase tfinal?");
 lt = kount;
	
 printf("@ [tfinal      solution[1][lt]]\n");
 printf("  [%.2e  ",tmv[lt]);
 printf("%12.8f] \n\n",yy[1][lt]);
 if(NCATM == 1){
   printf("@ Final Atm CO2: ");
   printf("%12.8f \n",yy[NOCT*NB+1][lt]/PPMTOMMSQ/CNTI);
 }

printf("\n@ Checking and writing output (.dat) files\n");
 writedat(tmv,yy,lt,tcb0,spm,cac,mgc,s4c,dsv,zv,nz,svrestart,fpsvstr);

printf("\n@ Freeing memory\n");
 initfree(4);

 return(0);	
}

