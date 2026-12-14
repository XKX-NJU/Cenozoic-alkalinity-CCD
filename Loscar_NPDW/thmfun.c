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

void add_circulation_flux(double *y, double *yp_temp, int fconv_type, double thc_val, 
                          double tsol_val, double *vb, double ga, double ta, double gi, double ti) 
{
    double fa=0.4, fi=0.3, fp=0.3;

    if (fconv_type == 1) { 
        
        yp_temp[4] += ( ga*thc_val*y[5] + ta*thc_val*y[7] - thc_val*y[4] ) / vb[4];  
        yp_temp[5] += ( gi*thc_val*y[6] + ti*thc_val*y[8] - ga*thc_val*y[5] ) / vb[5];  
        yp_temp[6] += (                     gi*thc_val*(y[9] - y[6]) ) / vb[6];     
        yp_temp[7] += (                        thc_val*(y[10]- y[7]) ) / vb[7];     
        yp_temp[8] += (                     ga*thc_val*(y[7] - y[8]) ) / vb[8];     
        yp_temp[9] += (                     gi*thc_val*(y[8] - y[9]) ) / vb[9];     
        yp_temp[10]+= (                        thc_val*(y[4] - y[10])) / vb[10];    
    } 
    else if (fconv_type == 2) {
        
        yp_temp[6] += ( ga*thc_val*y[5] + ta*thc_val*y[9] - thc_val*y[6] ) / vb[6]; 
        yp_temp[5] += ( gi*thc_val*y[4] + ti*thc_val*y[8] - ga*thc_val*y[5] ) / vb[5]; 
        yp_temp[4] += (                     gi*thc_val*(y[7] - y[4]) ) / vb[4];     
        yp_temp[9] += (                        thc_val*(y[10]- y[9]) ) / vb[9];     
        yp_temp[8] += (                     ga*thc_val*(y[9] - y[8]) ) / vb[8];     
        yp_temp[7] += (                     gi*thc_val*(y[8] - y[7]) ) / vb[7];     
        yp_temp[10]+= (                        thc_val*(y[6] - y[10])) / vb[10];    

} 
    else if (fconv_type == 3) {
        
        yp_temp[4] += fa*thc_val*(y[7] - y[4]) / vb[4];      
        yp_temp[5] += fi*thc_val*(y[8] - y[5]) / vb[5];      
        yp_temp[6] += fp*thc_val*(y[9] - y[6]) / vb[6];      
        yp_temp[7] += fa*thc_val*(y[10]- y[7]) / vb[7];      
        yp_temp[8] += fi*thc_val*(y[10]- y[8]) / vb[8];      
        yp_temp[9] += fp*thc_val*(y[10]- y[9]) / vb[9];      
        yp_temp[10]+= (fa*thc_val*(y[4]-y[10]) + 
                       fi*thc_val*(y[5]-y[10]) + 
                       fp*thc_val*(y[6]-y[10]))/vb[10];      
    }
}

void thmfun(double *y, double *yp, 
            int fconv1, int fconv2, double thc, 
            double trans_factor,
            double tsol, double ttol, double *mvl,
            double *mhdl, double *vb, double ga, double ta,
            double gi, double ti)
{
    int k;
    double weight1, weight2;

#ifndef FTYS
    ttol = tsol; 
    tsol = ttol; 
#endif

    for(k=1; k<=NB; k++)
        yp[k] = 0.0;

    if (trans_factor < 0.0) trans_factor = 0.0;
    if (trans_factor > 1.0) trans_factor = 1.0;

    weight1 = 1.0 - trans_factor;
    weight2 = trans_factor;

    if (weight1 > 0.000001) {
        add_circulation_flux(y, yp, fconv1, thc * weight1, tsol * weight1, vb, ga, ta, gi, ti);
    }

    if (weight2 > 0.000001) {
        add_circulation_flux(y, yp, fconv2, thc * weight2, tsol * weight2, vb, ga, ta, gi, ti);
    }

#ifdef FTYS 
    
    yp[11] += ttol*( y[2]-y[11])/vb[11];        
    yp[13] += ttol*(y[11]-y[13])/vb[13];        
    yp[8]  += ttol*(y[13]- y[8])/vb[8];         
    yp[5]  += ttol*( y[8]- y[5])/vb[5];         
    yp[2]  += ttol*( y[5]- y[2])/vb[2];         
#endif  
    
    for(k=1; k<=3; k++){
        yp[k]   +=  mvl[k]*(y[k+3]-y[k]  )/vb[k]  ; 
        yp[k+3] +=  mvl[k]*(y[k]  -y[k+3])/vb[k+3]; 
        yp[k+6] += mhdl[k]*(y[10] -y[k+6])/vb[k+6]; 
        yp[10]  += mhdl[k]*(y[k+6]-y[10] )/vb[10] ; 
    }

#ifdef FTYS 
     
    yp[12] += mvl[4]*(y[11]-y[12])/vb[12];        
    yp[11] += mvl[4]*(y[12]-y[11])/vb[11];        
    yp[12] += mvl[5]*( y[5]-y[12])/vb[12];        
    yp[5]  += mvl[5]*(y[12]- y[5])/vb[5];         
    yp[11] += mhdl[4]*(y[13]-y[11])/vb[11];       
    yp[13] += mhdl[4]*(y[11]-y[13])/vb[13];       
#endif 
}

