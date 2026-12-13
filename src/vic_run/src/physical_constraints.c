/******************************************************************************
* @section DESCRIPTION
*
* This routine refines the Newton increments using a backtracking line search
* and imposes physical constraints on the trial state variables.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief Refine Newton increments using physical constraints and line search.
******************************************************************************/
int
physical_constraints(size_t             Nstate,
                     double             step_dt,
                     double             fOld,
                     double             slopeInit,
                     double            *fScale,
                     double            *mat_RHS,
                     double            *mat_state,
                     force_data_struct *force,
                     energy_bal_struct *energy,
                     cell_data_struct  *cell,
                     snow_data_struct  *snow,
                     soil_con_struct   *soil_con,
                     veg_var_struct    *veg_var,
                     veg_lib_struct    *veg_lib)
{
    int ErrorFlag;
    const double PEPS = 1.0e-7;
    const double CAP_OVER = 0.05;
    size_t i, j, iLine, nidx;
	size_t Nsnow = snow->Nsnow;
	size_t Nnode = cell->Nnode;
    double lambda = 1.0;
    double fNew = 0.0;
    double delt_t, delt_q;
    double frac_liq, frac_ice;
    double alpha = 1.0e-4;
    double lambda_min = 0.1;
    double increment;
    double residual[MAX_STATES] = {0};
    double *pack_T = snow->pack_T;
    double *soil_T = cell->soil_T;
    double *theta_moist = snow->theta_moist;
    double *total_matric = cell->total_matric;

    // 线搜索和物理约束
    for (iLine = 0; iLine < 5; iLine++) {
        for (i = 0, j = 0; i < Nnode; i++, j+=2) {
            // 检查温度是否跨过冰点温度
            delt_t = lambda * mat_RHS[j];
            if (i < Nsnow) {
                if (mat_state[j] + delt_t > CONST_TKFRZ) {
                    delt_t = (CONST_TKFRZ - mat_state[j]) * 0.5;
                }
                delt_q = lambda * mat_RHS[j+1];
                frac_liq = SnowFreezingCurve(SNOWLIQ_FLAG, mat_state[j], 0.0);
                frac_ice = mat_state[j+1] - frac_liq;
                if (-delt_q > frac_liq) {
                    delt_q = -0.5 * frac_liq;
                }
                else if (delt_q > 1.0 - frac_liq - frac_ice) {
                    delt_q = 0.5 * (1.0 - frac_liq - frac_ice);
                }

                pack_T[i] = mat_state[j] + delt_t;
                theta_moist[i] = mat_state[j+1] + delt_q;
            }
            else {
                nidx = i - Nsnow;
                delt_q = lambda * mat_RHS[j+1];
                double diff_psi = 0.0 - mat_state[j+1];
                double q_limit = diff_psi - copysign(CAP_OVER, diff_psi);
                double scale_q = 1.0, scale_t = 1.0;
                if (fabs(diff_psi) > CAP_OVER) {
                    if ((diff_psi >= 0.0 && delt_q > q_limit) ||
                        (diff_psi < 0.0 && delt_q < q_limit)) {
                        scale_q = q_limit / delt_q;
                    }
                }
                double xPsi0 = mat_state[j+1] + delt_q * scale_q;;
                double Tfrz = calc_tkfrz(xPsi0, NULL);
                double diff_Tfrz = Tfrz - mat_state[j];
                double t_limit = diff_Tfrz + copysign(PEPS, diff_Tfrz);
                if ((diff_Tfrz >= 0.0 && delt_t > t_limit) || 
                    (diff_Tfrz < 0.0 && delt_t < t_limit)) {
                    scale_t = t_limit / delt_t;
                }
                double scale = min(1.0, min(scale_q, scale_t));
                delt_q *= scale;
                delt_t *= scale;
                // 更新状态变量
                soil_T[nidx] = mat_state[j] + delt_t;
                total_matric[nidx] = mat_state[j+1] + delt_q;
            }
        }

        // 更新雪层和土层固液分数比例并调整温度
        CalcPhaseChange(energy, cell, snow, soil_con);

        /* Recalculate residual at trial state */
        update_fluxes(step_dt, force, 
                      energy, 
                      cell, snow,
                      soil_con,
                      veg_var, veg_lib);

        // 计算残差向量
        ErrorFlag = calc_resid_vec(step_dt, residual,
                                   energy, cell,
                                   snow, soil_con);

        if (ErrorFlag == ERROR) {
            return (ERROR);
        }

        /* Calculate scaled residual norm */
        fNew = 0.0;
        for (i = 0; i < Nstate; i++) {
            increment = fScale[i] * residual[i];
            fNew += 0.5 * increment * increment;
        }

        /* Check Armijo condition */
        if (fNew <= fOld + alpha * lambda * slopeInit) {
            break;
        }

        /* Reduce step length */
        lambda = max(lambda_min, 0.5 * lambda);
    }
    
    // 线搜索失败返回 ERROR，由外层做时间步减半
    if (iLine >= 5) {
        log_warn("physical_constraints: line search failed, "
                 "fNew = %.4f, fOld = %.4f, slopeInit = %.4f, lambda = %.4f",
                  fNew, fOld, slopeInit, lambda);
                 
        return (ERROR);
    }
    else {
        for (i = 0; i < Nstate; i++) {
            mat_RHS[i] = residual[i];
        }
    }

    return (0);
}