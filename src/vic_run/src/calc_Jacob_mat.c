/******************************************************************************
* @section DESCRIPTION
*
* This routine was written to handle the various calls and data
* handling needed to solve the various components of the new VIC
* snow code for both the full_energy and water_balance models.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief        This routine was written to handle the various calls and data
*               handling needed to solve the various components of the new VIC
*               snow code for both the full_energy and water_balance models.
******************************************************************************/
int
calc_Jacob_mat(double             step_dt,
               double            *mat_LHS,
               energy_bal_struct *energy,
               cell_data_struct  *cell,
               snow_data_struct  *snow,
               soil_con_struct   *soil_con)
{
    extern parameters_struct param;

    /* Initialize variables */
	size_t i, j, nidx, idx;
	size_t Nsnow = snow->Nsnow;
    size_t Nsoil = cell->Nsoil;
	size_t Nnode = cell->Nnode;
    size_t sidx = 2 * Nsnow + 1;
    double coverage = snow->coverage;
    double infil_area = cell->infil_area;
    double zc_node[MAX_SNOWS+1] = {0};
    double fact[MAX_NODES] = {0};
    double dEdT_snow = energy->dEdT_snow;
    double dEdT_soil = energy->dEdT_soil;
    double dEdT_terms = energy->dEdT_terms;
    double devap_snow = energy->devap_snow;
    double devap_soil = energy->devap_soil;
    double devap_terms = energy->devap_terms;
	double *T = energy->T;
    double *last_T = energy->last_T;
    double *dCs_dT = energy->dCs_dT;
    double *dCm_dT = energy->dCm_dT;
	double *dz_soil = soil_con->dz_soil;
    double *zc_soil = soil_con->zc_soil;
    double *zc_snow = snow->zc_snow;
    double *dz_snow = snow->dz_snow;
    double *Zsum_snow = snow->Zsum_snow;
    double *Cs_node = energy->Cs_node;
    double *Cm_node = energy->Cm_node;
    double *dWdQ_surf = energy->dWdQ_surf;
    double *dWdE_surf = energy->dWdE_surf;
    double *dEdW_left = energy->dEdW_left;
    double *dEdW_right = energy->dEdW_right;
    double *dEdT_left = energy->dEdT_left;
    double *dEdT_right = energy->dEdT_right;
    double *dWdQ_left = energy->dWdQ_left;
    double *dWdQ_right = energy->dWdQ_right;
    double *dWdE_left = energy->dWdE_left;
    double *dWdE_right = energy->dWdE_right;
    double *dCs_dtheta = energy->dCs_dtheta;
    double *dwat_dpsi0 = cell->dwat_dpsi0;
    double *dtheta_dT = energy->dtheta_dT;
    double *dCs_dpsi0 = cell->dCs_dpsi0;
    double *dCm_dpsi0 = cell->dCm_dpsi0;
    double *theta_ice = snow->theta_ice;
    double *snow_frac = snow->snow_frac;
    double *SnowLiq_deriv = snow->SnowLiq_deriv;
    double *moist = cell->moist;
    double *dtransp_dT = cell->dtransp_dT;
    double *dtransp_dpsi = cell->dtransp_dpsi;
    double *last_moist = cell->last_moist;
    double *theta_moist = snow->theta_moist;
    double *last_thtmoist = snow->last_thtmoist;
    double *dFracLiq_dT = energy->dFracLiq_dT;
    double *dcompress_dpsi = cell->dcompress_dpsi;

	/* 计算临时距离节点 */
    for (i = 0; i < Nsnow; i++) {
        zc_node[i] = zc_snow[i];
    }
    if (cell->IS_VEG) {
        zc_node[Nsnow] = zc_soil[0] + Zsum_snow[Nsnow-1];
    }
    else if (cell->IS_GLAC) {
        zc_node[Nsnow] = cell->h2osfc * 0.5 + Zsum_snow[Nsnow-1];
    }

    // 计算固定的时间步长系数
    size_t tmp_Nsnow = Nsnow;
    double capr = 0.34;  // heat capacity ratio
    for (i = 0; i < Nnode; i++) {
        if (Nsnow > 0 && i < Nsnow) {
            if (i == 0) {
                fact[i] = step_dt / 0.5 / (zc_node[i] + capr * zc_node[i+1]);
            }
            else {
                fact[i] = step_dt / dz_snow[i];
            }
        }
        else if (i == Nsnow && cell->h2osfc > param.TOL_A) {
            fact[i] = step_dt / (0.5 * cell->h2osfc);
            tmp_Nsnow++;
        }
        else {
            if (i == 0) {
                fact[i] = step_dt / 0.5 / (zc_soil[i] + capr * zc_soil[i+1]);
            }
            else {
                nidx = i - tmp_Nsnow;
                fact[i] = step_dt / dz_soil[nidx];
            }
        }
    }

    // ============================================================
    //     构建Jacobian矩阵
    // ============================================================
    for (i = 0, j = 0; i < Nnode; i++, j+=2) {
        if (i < Nsnow) {
            double SnowLiqFrac = 1.0 - snow_frac[i];
            if (i == 0) {
                // 主对角项(本层能量对温度的导数) dE(i)/dT(i)
                idx = get_band_idx(j, j);
                mat_LHS[idx] = (dEdT_left[i] - dEdT_snow) * fact[i] + Cs_node[i] + CONST_LATICE * CONST_RHOFW * 
                                dtheta_dT[i] + dCs_dT[i] * (T[i] - last_T[i]) + (dCm_dT[i] + CONST_LATICE * 
                                CONST_RHOFW * dFracLiq_dT[i]) * (theta_moist[i] - last_thtmoist[i]);

                // 主对角项(本层能量对水量的导数) dE(i)/dθ(i)
                idx = get_band_idx(j, j+1);
                mat_LHS[idx] = (-1.0 + SnowLiqFrac) * CONST_LATICE * CONST_RHOFW + dCs_dtheta[i] *
                                (T[i] - last_T[i]) + Cm_node[i] + fact[i] * dEdW_left[i] + 
                                CONST_LATICE * CONST_RHOFW * (T[i] - last_T[i]) * dFracLiq_dT[i];
            }
            else if (i < Nsnow - 1) {
                // 主对角项(本层能量对温度的导数) dE(i)/dT(i)
                idx = get_band_idx(j, j);
                mat_LHS[idx] = (dEdT_left[i] - dEdT_right[i-1]) * fact[i] + Cs_node[i] + CONST_LATICE * 
                                CONST_RHOFW * dtheta_dT[i] + dCs_dT[i] * (T[i] - last_T[i]) + (dCm_dT[i] +
                                CONST_LATICE * CONST_RHOFW * dFracLiq_dT[i]) * (theta_moist[i] - last_thtmoist[i]);

                // 主对角项(本层能量对水量的导数) dE(i)/dθ(i)
                idx = get_band_idx(j, j+1);
                mat_LHS[idx] = (-1.0 + SnowLiqFrac) * CONST_LATICE * CONST_RHOFW + dCs_dtheta[i] * (T[i] - 
                                last_T[i]) + Cm_node[i] + fact[i] * (dEdW_left[i] - dEdW_right[i-1]) + 
                                CONST_LATICE * CONST_RHOFW * (T[i] - last_T[i]) * dFracLiq_dT[i];
            }
            else {
                // 主对角项(本层能量对温度的导数) dE(i)/dT(i)
                idx = get_band_idx(j, j);
                mat_LHS[idx] = (dEdT_left[i] - dEdT_right[i-1]) * fact[i] + Cs_node[i] + CONST_LATICE * 
                                CONST_RHOFW * dtheta_dT[i] + dCs_dT[i] * (T[i] - last_T[i]) + (dCm_dT[i] +
                                CONST_LATICE * CONST_RHOFW * dFracLiq_dT[i]) * (theta_moist[i] - last_thtmoist[i]);

                // 主对角项(本层能量对水量的导数) dE(i)/dθ(i)
                idx = get_band_idx(j, j+1);
                mat_LHS[idx] = (-1.0 + SnowLiqFrac) * CONST_LATICE * CONST_RHOFW + dCs_dtheta[i] * (T[i] - 
                                last_T[i]) + Cm_node[i] + fact[i] * (dEdW_left[i] - dEdW_right[i-1]) + 
                                CONST_LATICE * CONST_RHOFW * (T[i] - last_T[i]) * dFracLiq_dT[i];
            }

            // 上对角项(上层温度对本层温度的导数) dE(i-1)/dT(i)
            if (i > 0) {
                idx = get_band_idx(j-2, j);
                mat_LHS[idx] = fact[i-1] * dEdT_right[i-1];
            }

            // 下对角项(下层温度对本层温度的导数) dE(i+1)/dT(i)
            if (i < Nsnow - 1) {
                idx = get_band_idx(j+2, j);
                mat_LHS[idx] = -fact[i+1] * dEdT_left[i];
            }
            else {
                idx = get_band_idx(j+2, j);
                mat_LHS[idx] = -fact[i+1] * dEdT_left[i] * coverage;               
            }

            // 上对角项(上层温度对本层水量的导数) dE(i-1)/dθ(i)
            if (i > 0) {
                idx = get_band_idx(j-2, j+1);
                mat_LHS[idx] = fact[i-1] * dEdW_right[i-1];
            }

            // 下对角项(下层温度对本层水量的导数) dE(i+1)/dθ(i)
            if (i < Nsnow - 1) {
                idx = get_band_idx(j+2, j+1);
                mat_LHS[idx] = -fact[i+1] * dEdW_left[i];
            }
            else {
                idx = get_band_idx(j+2, j+1);
                mat_LHS[idx] = -fact[i+1] * dEdW_left[i] * coverage;                
            }

            // 主对角项(本层水量对液态水的导数) dW(i)/dθ(i)
            idx = get_band_idx(j+1, j+1);
            mat_LHS[idx] = fact[i] * SnowLiq_deriv[i] * SnowLiqFrac + 1.0;

            // 下对角项(下层水量对本层水量的导数) dW(i+1)/dθ(i)
            if (i < Nsnow - 1) {
                if (theta_ice[i+1] <= param.SNOW_MAX_LIQUID_FRAC) {
                    idx = get_band_idx(j+3, j+1);
                    mat_LHS[idx] = -fact[i+1] * SnowLiq_deriv[i] * SnowLiqFrac;
                }
            }
            else {
                // 雪层水量变化对表层土壤入渗通量的影响
                if (sidx - (j + 1) <= LAPACK_KL) {
                    idx = get_band_idx(sidx, j+1);
                    mat_LHS[idx] -= fact[Nsnow] * infil_area * SnowLiq_deriv[i] * SnowLiqFrac * coverage;
                }               
            }

            // 主对角项(本层水量对温度的导数) dW(i)/dT(i)
            if (i == 0) {
                idx = get_band_idx(j+1, j);
                mat_LHS[idx] = fact[i] * (SnowLiq_deriv[i] * dtheta_dT[i] - devap_snow);
            }
            else {
                idx = get_band_idx(j+1, j);
                mat_LHS[idx] = fact[i] * SnowLiq_deriv[i] * dtheta_dT[i];
            }

            // 下对角项(下层水量对本层温度的导数) dW(i+1)/dT(i)
            if (i < Nsnow - 1) {
                if (theta_ice[i+1] <= param.SNOW_MAX_LIQUID_FRAC) {
                    idx = get_band_idx(j+3, j);
                    mat_LHS[idx] = -fact[i+1] * SnowLiq_deriv[i] * dtheta_dT[i];
                }
            }
            else {
                // 底层雪层温度变化对表层土壤入渗通量的影响
                if (sidx - j <= LAPACK_KL) {
                    idx = get_band_idx(sidx, j);
                    mat_LHS[idx] -= fact[Nsnow] * infil_area * SnowLiq_deriv[i] * dtheta_dT[i] * coverage;
                }
            }
        }
        else {
            nidx = i - Nsnow;
            if (nidx == 0) {
                if (cell->h2osfc > param.TOL_A || Nsnow > 0) {
                    // 主对角项(本层能量对温度的导数) dE(i)/dT(i)
                    idx = get_band_idx(j, j);
                    mat_LHS[idx] = (dEdT_left[i] - dEdT_soil * (1.0 - coverage) - dEdT_right[i-1] * coverage) * fact[i] + 
                                 Cs_node[i] + CONST_LATICE * CONST_RHOFW * dtheta_dT[i] + dCs_dT[i] * (T[i] - last_T[i]) + 
                                (dCm_dT[i] + CONST_LATICE * CONST_RHOFW * dFracLiq_dT[i]) * (moist[nidx] - last_moist[nidx]);

                    // 主对角项(本层能量对基质势的导数) dE(i)/dψ(i)
                    idx = get_band_idx(j, j+1);
                    mat_LHS[idx] = Cm_node[i] * dwat_dpsi0[nidx] + dCs_dpsi0[nidx] * (T[i] - last_T[i]) + dCm_dpsi0[nidx] * 
                                (moist[nidx] - last_moist[nidx]) + fact[i] * (dEdW_left[i] - coverage * dEdW_right[i-1]);
                    // 如果土层存在冰
                    if (dtheta_dT[i] > DBL_MIN) {
                        mat_LHS[idx] -= CONST_LATICE * CONST_RHOFW * dwat_dpsi0[nidx];
                    }

                    // 主对角项(本层水量对基质势的导数) dW(i)/dψ(i)
                    idx = get_band_idx(j+1, j+1);
                    mat_LHS[idx] = fact[i] * (dWdQ_left[i] + dtransp_dpsi[nidx]) + 
                                   dcompress_dpsi[nidx] + dwat_dpsi0[nidx];

                    // 主对角项(本层水量对温度的导数) dW(i)/dT(i)
                    idx = get_band_idx(j+1, j);
                    mat_LHS[idx] = fact[i] * (dWdE_left[i] + dtransp_dT[nidx] - 
                                   devap_soil * (1.0 - coverage));
                }
                else {
                    // 主对角项(本层能量对温度的导数) dE(i)/dT(i) 
                    idx = get_band_idx(j, j); // 表土层裸露于大气
                    mat_LHS[idx] = (dEdT_left[i] - dEdT_terms) * fact[i] + Cs_node[i] + CONST_LATICE * 
                                    CONST_RHOFW * dtheta_dT[i] + dCs_dT[i] * (T[i] - last_T[i]) + (dCm_dT[i] +
                                    CONST_LATICE * CONST_RHOFW * dFracLiq_dT[i]) * (moist[nidx] - last_moist[nidx]);

                    // 主对角项(本层能量对基质势的导数) dE(i)/dψ(i)
                    idx = get_band_idx(j, j+1);
                    mat_LHS[idx] = Cm_node[i] * dwat_dpsi0[nidx] + dCs_dpsi0[nidx] * (T[i] - last_T[i]) + 
                                   dCm_dpsi0[nidx] * (moist[nidx] - last_moist[nidx]) + fact[i] * dEdW_left[i];
                    // 如果土层存在冰
                    if (dtheta_dT[i] > DBL_MIN) {
                        mat_LHS[idx] -= CONST_LATICE * CONST_RHOFW * dwat_dpsi0[nidx];
                    }

                    // 主对角项(本层水量对基质势的导数) dW(i)/dψ(i)
                    idx = get_band_idx(j+1, j+1);
                    mat_LHS[idx] = fact[i] * (dWdQ_left[i] + dtransp_dpsi[nidx]) +
                                dcompress_dpsi[nidx] + dwat_dpsi0[nidx];

                    // 主对角项(本层水量对温度的导数) dW(i)/dT(i)
                    idx = get_band_idx(j+1, j);
                    mat_LHS[idx] = fact[i] * (dWdE_left[i] + dtransp_dT[nidx] - devap_terms);
                }
            }
            else {
                // 主对角项(本层能量对温度的导数) dE(i)/dT(i) 
                idx = get_band_idx(j, j);
                mat_LHS[idx] = (dEdT_left[i] - dEdT_right[i-1]) * fact[i] + Cs_node[i] + CONST_LATICE * 
                                CONST_RHOFW * dtheta_dT[i] + dCs_dT[i] * (T[i] - last_T[i]) + (dCm_dT[i] +
                                CONST_LATICE * CONST_RHOFW * dFracLiq_dT[i]) * (moist[nidx] - last_moist[nidx]);

                // 主对角项(本层能量对水量的导数) dE(i)/dψ(i)
                idx = get_band_idx(j, j+1);
                mat_LHS[idx] = Cm_node[i] * dwat_dpsi0[nidx] + dCs_dpsi0[nidx] * (T[i] - last_T[i]) + dCm_dpsi0[nidx] * 
                              (moist[nidx] - last_moist[nidx]) + fact[i] * (dEdW_left[i] - dEdW_right[i-1]);
                // 如果土层存在冰
                if (dtheta_dT[i] > DBL_MIN) {
                    mat_LHS[idx] -= CONST_LATICE * CONST_RHOFW * dwat_dpsi0[nidx];
                }

                // 主对角项(本层水量对液态水的导数) dW(i)/dθ(i)
                idx = get_band_idx(j+1, j+1);
                mat_LHS[idx] = fact[i] * (dWdQ_left[i] - dWdQ_right[i-1] + dtransp_dpsi[nidx]) +
                               dcompress_dpsi[nidx] + dwat_dpsi0[nidx];

                // 主对角项(本层水量对温度的导数) dW(i)/dT(i)
                idx = get_band_idx(j+1, j);
                mat_LHS[idx] = fact[i] * (dWdE_left[i] - dWdE_right[i-1] + dtransp_dT[nidx]);
            }

            // 上对角项(上层温度对本层温度的导数) dE(i-1)/dT(i)
            if ((nidx > 0) || (nidx == 0 && Nsnow > 0)) {
                idx = get_band_idx(j-2, j);
                mat_LHS[idx] = fact[i-1] * dEdT_right[i-1];
            }

            // 下对角项(下层温度对本层温度的导数) dE(i+1)/dT(i)
            if (i < Nnode - 1) {
                idx = get_band_idx(j+2, j);
                mat_LHS[idx] = -fact[i+1] * dEdT_left[i];
            }

            // 上对角项(上层能量对本层水量的导数) dE(i-1)/dθ(i)
            if ((nidx > 0) || (nidx == 0 && Nsnow > 0)) {
                idx = get_band_idx(j-2, j+1);
                mat_LHS[idx] = fact[i-1] * dEdW_right[i-1];
            }

            // 下对角项(下层能量对本层水量的导数) dE(i+1)/dθ(i)
            if (i < Nnode - 1) {
                idx = get_band_idx(j+2, j+1);
                mat_LHS[idx] = -fact[i+1] * dEdW_left[i];
            }

            // 上对角项(上层水量对本层水量的导数) dW(i-1)/dθ(i)
            if (nidx > 0 || (nidx == 0 && Nsnow > 0)) {
                idx = get_band_idx(j-1, j+1);
                mat_LHS[idx] = fact[i-1] * dWdQ_right[i-1];
            }

            // 下对角项(下层水量对本层水量的导数) dW(i+1)/dθ(i)
            if (nidx < Nsoil - 1) {
                idx = get_band_idx(j+3, j+1);
                mat_LHS[idx] = -fact[i+1] * dWdQ_left[i];
            }

            // 上对角项(上层水量对本层温度的导数) dW(i-1)/dT(i)
            if (nidx > 0 || (nidx == 0 && Nsnow > 0)) {
                idx = get_band_idx(j-1, j);
                mat_LHS[idx] = fact[i-1] * dWdE_right[i-1];
            }

            // 下对角项(下层水量对本层温度的导数) dW(i+1)/dT(i) 
            if (nidx < Nsoil - 1) {
                idx = get_band_idx(j+3, j);
                mat_LHS[idx] = -fact[i+1] * dWdE_left[i];
            }

            // 交叉项(地表入渗对于温度的导数)
            if ((j <= sidx) ? (sidx - j <= LAPACK_KL) : (j - sidx <= LAPACK_KU)) {
                idx = get_band_idx(sidx, j);
                mat_LHS[idx] -= fact[Nsnow] * dWdE_surf[nidx];
            }

            // 交叉项(地表入渗对于水量的导数)
            if ((j+1 <= sidx) ? (sidx - (j+1) <= LAPACK_KL) : (j+1 - sidx <= LAPACK_KU)) {
                idx = get_band_idx(sidx, j+1);
                mat_LHS[idx] -= fact[Nsnow] * dWdQ_surf[nidx];
            }
        }
    }

    return (0);
}