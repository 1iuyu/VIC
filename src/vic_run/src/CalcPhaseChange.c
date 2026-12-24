/******************************************************************************
 * @section DESCRIPTION
 *
 * Calculate the phase change (melting/freezing) of snow water and soil water.
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    Calculate the phase change (melting/freezing) of snow and soil 
 *           water, re-adjust the ice and liquid mass, and layer temperature.
 *****************************************************************************/
int
CalcPhaseChange(energy_bal_struct *energy,
                cell_data_struct  *cell,
                snow_data_struct  *snow,
                soil_con_struct   *soil_con)
{
    /* Initialize variables */
    size_t i, nidx, iter, max_iter;
    size_t Nsnow = snow->Nsnow;
    size_t Nnode = cell->Nnode;
    bool ADJUST_TEMP = false;
    double tmp_ice, tmp_T, tmp_tkfrz;
    double EnergyRes = 0.0;
    double equil_liq = 0.0;
    double tempInc = 0.0;
    double frac_liq = 0.0;
    double critDiff = 0.0;
    double ice_trial = 0.0;
    double coverage = snow->coverage;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *moist = cell->moist;
    double *soil_T = cell->soil_T;
    double *pack_T = snow->pack_T;
    double *dz_snow = snow->dz_snow;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *theta_moist = snow->theta_moist;
    double *last_T = energy->last_T;
    double *dtheta_dT = energy->dtheta_dT;
    double *Cs_node = energy->Cs_node;
    double *last_ice = cell->last_ice;
    double *last_thtice = snow->last_thtice;
    double *total_matric = cell->total_matric;
    double *Wpwp_node = soil_con->Wpwp_node;
    double *Wsat_node = soil_con->Wsat_node;

    // 保存临时变量
    for (i = 0; i < Nnode; i++) {
        if (i < Nsnow) {
            tmp_ice = last_thtice[i];
            tmp_T = pack_T[i];
            tmp_tkfrz = CONST_TKFRZ;
        }
        else {
            nidx = i - Nsnow;
            tmp_ice = last_ice[nidx];
            tmp_T = soil_T[nidx];
            tmp_tkfrz = calc_tkfrz(total_matric[nidx], NULL);
            moist[nidx] = SoilWaterRetentionCurve(MOIST_FLAG, nidx, 0.0,
                                                  total_matric[nidx], 0.0, soil_con);
        }

        /* Initialize temperature iteration */
        double xTemp = tmp_T;
        double tempMin = tmp_T - 10.0;
        double tempMax = tmp_T + 10.0;

        /* ============================================================
        *     Energy-conserving phase change iteration
        * ============================================================ */
        max_iter = ADJUST_TEMP ? 100 : 1;
        for (iter = 0; iter < max_iter; iter++) {

            /* Restrict temperature using the iteration bracket */
            if (xTemp <= tempMin || xTemp >= tempMax) {
                xTemp = 0.5 * (tempMin + tempMax);
            }

            // 更新诊断变量
            if (i < Nsnow) {
                frac_liq = SnowFreezingCurve(SNOWLIQ_FLAG, xTemp, 0.0);
                theta_liq[i] = theta_moist[i] * frac_liq;
                theta_ice[i] = theta_moist[i] * (1.0 - frac_liq) * (CONST_RHOFW / CONST_RHOICE);
                ice_trial = theta_ice[i];
            }
            else {
                /* Calculate equilibrium liquid water content */
                equil_liq = frozen_soil(nidx, tmp_tkfrz, xTemp, moist, soil_con);
                equil_liq = max(Wpwp_node[nidx], min(equil_liq, Wsat_node[nidx]));

                /* Calculate ice content (water equivalent) */
                ice_trial = (moist[nidx] - equil_liq) * (CONST_RHOFW / CONST_RHOICE);
            }

            if (ADJUST_TEMP) {
                /* Calculate energy residual */
                EnergyRes = -Cs_node[i] * (xTemp - last_T[i]) +
                            CONST_RHOICE * CONST_LATICE * (ice_trial - tmp_ice);

                /* Update temperature bracket */
                if (EnergyRes < 0.0) {
                    tempMax = min(xTemp, tempMax);
                }
                else {
                    tempMin = max(tempMin, xTemp);
                }

                /* Calculate Newton iteration increment */
                tempInc = EnergyRes / (Cs_node[i] + CONST_RHOFW * CONST_LATICE * dtheta_dT[i]);
                
                /* Check convergence */
                if (fabs(EnergyRes) < 1.0e-4 || fabs(tempInc) < 1.0e-6) {
                    break;
                }
                /* Handle the discontinuity at the critical freezing temperature */
                if (i < Nsnow) {
                    if (tempInc > CONST_TKFRZ - xTemp) {
                        tempInc = (CONST_TKFRZ - xTemp) * 0.5;
                    }
                }
                else {
                    critDiff = tmp_tkfrz - xTemp;
                    if (critDiff > 0.0) {
                        if (tempInc > critDiff) {
                            tempInc = critDiff + 1.0e-7;
                        }
                    }
                    else {
                        if (tempInc < critDiff) {
                            tempInc = critDiff - 1.0e-7;
                        }
                    }
                }

                /* Update temperature */
                xTemp += tempInc;
            }
        }
        
        // 迭代失败处理
        if (iter >= 100) {
            return (ERROR);
        }

        /* ============================================================
        *     Update final liquid water and ice contents
        * ============================================================ */

        /* Calculate equilibrium liquid water at the final temperature */
        if (i < Nsnow) {
            frac_liq = SnowFreezingCurve(SNOWLIQ_FLAG, xTemp, 0.0);
            pack_T[i] = xTemp;
            theta_liq[i] = theta_moist[i] * frac_liq;
            theta_ice[i] = theta_moist[i] * (1.0 - frac_liq) * (CONST_RHOFW / CONST_RHOICE);
            pack_ice[i] = theta_ice[i] * (dz_snow[i] * coverage * CONST_RHOICE);
            pack_liq[i] = theta_liq[i] * (dz_snow[i] * coverage * CONST_RHOFW);
            // 更新雪层van Genuchten水力参数
            SetVGParamsSnow(i, snow);
        }
        else {
            equil_liq = frozen_soil(nidx, tmp_tkfrz, xTemp, moist, soil_con);
            equil_liq = max(Wpwp_node[nidx], min(equil_liq, Wsat_node[nidx]));

            /* Update temperature */
            soil_T[nidx] = xTemp;

            /* Update liquid water and ice */
            liq[nidx] = equil_liq;
            ice[nidx] = (moist[nidx] - equil_liq) * CONST_RHOFW / CONST_RHOICE;
        }
    }

    return (0);
}