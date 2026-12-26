/******************************************************************************
* @section DESCRIPTION
*
* Computes the saturation vapor pressure and saturation specific humidity,
* along with their temperature derivatives when requested. Saturation vapor 
* pressure is calculated using polynomial approximations over water and ice,
* respectively.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief        This routine computes the saturated vapor pressure
*
* @note         Flatau, P. J., Walko, R. L., and Cotton, W. R. (1992): 
*               Polynomial fits to saturation vapor pressure. 
*               Journal of Applied Meteorology, 31, 1507-1513.
******************************************************************************/
void
svp_flags(double  TK,
          double  pressure,
          double *esat_T,
          double *qsat_T,
          double *esdT,
          double *qsdT,
          int     flags)
{
    extern parameters_struct param;
    /* Saturation vapor pressure over water (temperature range 0C-100C), (kPa) */
    static const double SVP_A0 = 6.11213476;
    static const double SVP_A1 = 0.444007856;
    static const double SVP_A2 = 0.143064234e-01;
    static const double SVP_A3 = 0.264461437e-03;
    static const double SVP_A4 = 0.305903558e-05;
    static const double SVP_A5 = 0.196237241e-07;
    static const double SVP_A6 = 0.892344772e-10;
    static const double SVP_A7 = -0.373208410e-12;
    static const double SVP_A8 = 0.209339997e-15;

    /* Saturation vapor pressure over ice (temperature range -75C-0C), (kPa) */
    static const double SVP_B0 = 6.11123516;
    static const double SVP_B1 = 0.503109514;
    static const double SVP_B2 = 0.188369801e-01;
    static const double SVP_B3 = 0.420547422e-03;
    static const double SVP_B4 = 0.614396778e-05;
    static const double SVP_B5 = 0.602780717e-07;
    static const double SVP_B6 = 0.387940929e-09;
    static const double SVP_B7 = 0.149436277e-11;
    static const double SVP_B8 = 0.262655803e-14;

    /* Temperature derivative of saturation vapor pressure over water */
    static const double SVP_C0 = 0.444017302;
    static const double SVP_C1 = 0.286064092e-01;
    static const double SVP_C2 = 0.794683137e-03;
    static const double SVP_C3 = 0.121211669e-04;
    static const double SVP_C4 = 0.103354611e-06;
    static const double SVP_C5 = 0.404125005e-09;
    static const double SVP_C6 = -0.788037859e-12;
    static const double SVP_C7 = -0.114596802e-13;
    static const double SVP_C8 = 0.381294516e-16;

    /* Temperature derivative of saturation vapor pressure over ice */
    static const double SVP_D0 = 0.503277922;
    static const double SVP_D1 = 0.377289173e-01;
    static const double SVP_D2 = 0.126801703e-02;
    static const double SVP_D3 = 0.249468427e-04;
    static const double SVP_D4 = 0.313703411e-06;
    static const double SVP_D5 = 0.257180651e-08;
    static const double SVP_D6 = 0.133268878e-10;
    static const double SVP_D7 = 0.394116744e-13;
    static const double SVP_D8 = 0.498070196e-16;

    double es_local = 0.0;
    double esdT_local = 0.0;
    double temp = K_TO_C(TK);
    temp = min(100.0, max(-75.0, temp));
    
    // 计算饱和水汽压（如果需要）
    if (flags & (ESAT | QSAT | QSDT)) {
        if (temp > 0.0) {
            es_local = SVP_A0 + temp * (SVP_A1 + temp * 
                      (SVP_A2 + temp * (SVP_A3 + temp * 
                      (SVP_A4 + temp * (SVP_A5 + temp * 
                      (SVP_A6 + temp * (SVP_A7 + temp * 
                       SVP_A8)))))));
        }
        else {
            es_local = SVP_B0 + temp * (SVP_B1 + temp * 
                      (SVP_B2 + temp * (SVP_B3 + temp * 
                      (SVP_B4 + temp * (SVP_B5 + temp * 
                      (SVP_B6 + temp * (SVP_B7 + temp * 
                       SVP_B8)))))));
        }
    }
    
    // 计算esat_T
    if ((flags & (ESAT | QSAT | QSDT)) && esat_T != NULL) {
        *esat_T = es_local * 100.0;
    }
    
    // 计算esdT（如果需要）
    if (flags & (ESDT | QSDT)) {
        if (temp > 0.0) {
            esdT_local = SVP_C0 + temp * (SVP_C1 + temp * 
                        (SVP_C2 + temp * (SVP_C3 + temp * 
                        (SVP_C4 + temp * (SVP_C5 + temp * 
                        (SVP_C6 + temp * (SVP_C7 + temp * 
                         SVP_C8)))))));
        }
        else {
            esdT_local = SVP_D0 + temp * (SVP_D1 + temp * 
                        (SVP_D2 + temp * (SVP_D3 + temp * 
                        (SVP_D4 + temp * (SVP_D5 + temp * 
                        (SVP_D6 + temp * (SVP_D7 + temp * 
                         SVP_D8)))))));
        }
    }
    if ((flags & (ESDT | QSDT)) && esdT != NULL) {
        *esdT = esdT_local * 100.0;
    } 
    // 计算qsat_T和qsdT（如果需要）
    if (flags & (QSAT | QSDT)) {
        double vp = 1.0 / (pressure - 0.378 * (es_local * 100.0));
        double vp1 = param.SVP_RDAIR * vp;
        
        if (flags & QSAT) {
            *qsat_T = es_local * 100.0 * vp1;
        }
        
        if (flags & QSDT) {
            double vp2 = vp1 * vp;
            *qsdT = esdT_local * 100.0 * vp2 * pressure;
        }
    }
}