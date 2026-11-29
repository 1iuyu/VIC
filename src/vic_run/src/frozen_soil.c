/******************************************************************************
 * @section DESCRIPTION
 * 
 *    This subroutine computes the maximum amount of unfrozen water that
 *    can exist at the current temperature.
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    This subroutine computes the maximum amount of unfrozen water that
 *           can exist at the current temperature.
 *****************************************************************************/
double
frozen_soil(size_t             nidx,    // 节点索引
            double             soil_tkfrz,
            double             soil_T,
            double            *moist,
            soil_con_struct   *soil_con)
{
    double equil_liq;
    double xConst;
    double psiliq;

    // 通过 Clausius-Clapeyron 方程计算
    if (soil_T < soil_tkfrz) {
        xConst = CONST_LATICE / (CONST_G * CONST_TKFRZ);
        psiliq = xConst * (soil_T - CONST_TKFRZ);
        equil_liq = SoilWaterRetentionCurve(MOIST_FLAG, nidx,
                                            0.0, psiliq, 0.0, soil_con);
    }
    else {
        equil_liq = moist[nidx];
    }
    
    return (equil_liq);
}
