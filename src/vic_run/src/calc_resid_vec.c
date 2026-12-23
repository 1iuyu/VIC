/******************************************************************************
 * @section DESCRIPTION
 *
 * Calculate glacier accumulation and melt
 *****************************************************************************/

#include "vic_run.h"

/*****************************************************************************
  * @brief   Calculate glacier accumulation and melt using an energy balance
  *          approach for a two layer model
 *****************************************************************************/
int
calc_resid_vec(double             step_dt,
               double            *mat_RHS,
               energy_bal_struct *energy,
               cell_data_struct  *cell,
               snow_data_struct  *snow,
               soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    size_t i, j, nidx;
    size_t Nsoil = cell->Nsoil;
    size_t Nsnow = snow->Nsnow;
    size_t Nnode = cell->Nnode;
    size_t IFLAG = 0;
    double coverage = snow->coverage;
    double Qmax = 0.0;
    double fact[MAX_NODES] = {0};
    double FLOW[MAX_NODES] = {0};
    double EPSLON[MAX_NODES] = {0};
    // 指针赋值
    double *zc_snow = snow->zc_snow;
    double *dz_soil = soil_con->dz_soil;
    double *dz_snow = snow->dz_snow;
    double *zc_soil = soil_con->zc_soil;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *T = energy->T;
    double *last_liq = cell->last_liq;
    double *last_ice = cell->last_ice;
	double *matric = cell->matric;
    double *moist = cell->moist;
    double *Wsat_snow = snow->Wsat_snow;
    double *theta_liq = snow->theta_liq;
    double *theta_ice = snow->theta_ice;
    double *theta_moist = snow->theta_moist;
    double *last_thtice = snow->last_thtice;
    double *last_moist = cell->last_moist;
    double *last_thtmoist = snow->last_thtmoist;
    double *liquid_flux = energy->liquid_flux;
    double *transp_sink = cell->transp_sink;
	double *vapor_flux = energy->vapor_flux;
    double *lateral_flow = cell->lateral_flow;
    double *compress = cell->compress;
    double *ksat_node = soil_con->Ksat_node;
    double *Wsat_node = soil_con->Wsat_node;
    double *AbsSnowLyr = energy->AbsSnowLyr;
    double *kappa_int = energy->kappa_int;
    double *enthalpy = energy->enthalpy;
    double *last_enthalpy = energy->last_enthalpy;
    double *conduct_int = energy->conduct_int;
    double *dbaseflow_dT = cell->dbaseflow_dT;
    double *dbaseflow_dpsi = cell->dbaseflow_dpsi;

    // 计算临时节点深度
    size_t tmp_Nsnow = Nsnow;
    // 计算固定的时间步长系数
    double capr = 0.34;  // heat capacity ratio
    for (i = 0; i < Nnode; i++) {
        if (Nsnow > 0 && i < Nsnow) {
            if (i == 0) {
                fact[i] = step_dt / 0.5 / (zc_snow[i] + capr * zc_snow[i+1]);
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

    // 计算雪层和土层地表热通量
    double grnd_snow = 0.0;
    double grnd_soil = 0.0;
    double grnd_flux = 0.0;
    if (Nsnow > 0) {
        grnd_snow = energy->AbsSnowLyr[0] + energy->NetLongSnow -
                        energy->SensibleSnow - energy->LatentSnow + energy->advection;
        grnd_soil = energy->NetShortSoil + energy->NetLongSoil - 
                        energy->SensibleSoil - energy->LatentSoil + energy->advection;
        grnd_flux = grnd_snow * coverage + (1.0 - coverage) * grnd_soil;
    }
    else {
        grnd_flux = energy->shortwave + energy->longwave - 
                                energy->sensible - energy->latent + energy->advection;
        // 无显式雪层的融化量
        if (snow->swq > 0.0 && energy->Tgrnd > CONST_TKFRZ) {
            double swq_m = snow->swq / MM_PER_M;
            double melt_energy = max(grnd_flux, 0.0) * step_dt;
            double melt_mass = min(swq_m, melt_energy / (CONST_RHOFW * CONST_LATICE)); // m
            grnd_flux -= melt_mass * CONST_RHOFW * CONST_LATICE / step_dt;
            snow->snow_outflow = melt_mass * MM_PER_M / step_dt; // mm/s  
        }
        grnd_snow = grnd_flux;
        grnd_soil = grnd_flux;
    }
    energy->grnd_flux = grnd_flux;
    energy->grnd_snow = grnd_snow;
    energy->grnd_soil = grnd_soil;

    // 计算雪层和土层表面水通量
    double flux_snow = 0.0;
    double flux_soil = 0.0;
    double flux_grnd = 0.0;
    if (Nsnow > 0) {
        flux_snow = (snow->snow_dew + snow->snow_frost - 
                        snow->snow_evap - snow->snow_sublim) / CONST_RHOFW;
        flux_soil = (cell->infiltration + cell->soil_dew + cell->soil_frost - 
                    cell->soil_evap - cell->soil_sublim) / CONST_RHOFW;
        flux_grnd = flux_snow * coverage + (1.0 - coverage) * flux_soil;
    }
    else {
        flux_grnd = (cell->infiltration + cell->soil_dew + cell->soil_frost - 
                    cell->soil_evap - cell->soil_sublim) / CONST_RHOFW; // covent to m/s
        flux_snow = flux_grnd;
        flux_soil = flux_grnd;
    }

    // 计算土层侧向流出剖面
    double lateral_max = 0.0;
    for (i = 0; i < Nsoil; i++) {
        nidx = tmp_Nsnow + i;
        if (i == 0) {
            if (matric[i] >= 0.0) {
                // 允许侧向流出剖面
                lateral_flow[i] = ksat_node[i] * sin(soil_con->slope * 
                                (CONST_PI / 180.0)) * dz_soil[i];

                // 限制侧向流，使得该层不会仅因侧向流而脱饱和
                lateral_max = flux_grnd - liquid_flux[nidx] - vapor_flux[nidx] / CONST_RHOFW - 
                              transp_sink[i] - fact[nidx] * (liq[i] - last_liq[i] + CONST_RHOICE / 
                              CONST_RHOFW * (ice[i] - last_ice[i]));   // [m/s]
                if (lateral_max < 0.0) {
                    lateral_max = 0.0;
                }
                if (lateral_flow[i] > lateral_max) {
                    lateral_flow[i] = lateral_max;
                }
            } 
            else {
                lateral_flow[i] = 0.0;
                dbaseflow_dT[i] = 0.0;
                dbaseflow_dpsi[i] = 0.0;
            }
        }
        else if (i <= Nsoil - 1) {
            if (matric[i] >= 0.0) {
                // 计算侧向流出剖面
                lateral_flow[i] = ksat_node[i] * sin(soil_con->slope * 
                                    (CONST_PI / 180.0)) * dz_soil[i];
                
                // 限制侧向流，使该层不会脱饱和
                lateral_max = liquid_flux[nidx-1] - liquid_flux[nidx] + (vapor_flux[nidx-1] - vapor_flux[nidx]) / 
                              CONST_RHOFW - transp_sink[i] - fact[nidx] * (liq[i] - last_liq[i] + CONST_RHOICE / 
                              CONST_RHOFW * (ice[i] - last_ice[i]));
                
                if (lateral_max < 0.0) {
                    lateral_max = 0.0;
                }
                if (lateral_flow[i] > lateral_max) {
                    lateral_flow[i] = lateral_max;
                }
            }
            else {
                lateral_flow[i] = 0.0;
                dbaseflow_dT[i] = 0.0;
                dbaseflow_dpsi[i] = 0.0;
            }
        }
    }

    // 限制最大出流
    for (i = Nnode - 2; i > 0; i--) {
        bool restrict_node = false;
        if (i < Nsnow) {
            restrict_node = true;
            Qmax = (Wsat_snow[i] - theta_liq[i] - theta_ice[i]) * dz_snow[i] / step_dt;    
        }
        else {
            j = i - Nsnow;
            Qmax = (Wsat_node[j] - liq[j] - ice[j]) * dz_soil[j] / step_dt;
            restrict_node = (ice[j] > 0.0);
        }
        Qmax = max(0.0, Qmax);   
        if (restrict_node) {
            // 检查净流入水量是否超过最大容量
            if (liquid_flux[i-1] - liquid_flux[i] > Qmax) {
                IFLAG = 1;  
                if (liquid_flux[i-1] > 0.0) {
                    // 上层水向下流 - 限制上层通量
                    conduct_int[i-1] = 0.0;
                    liquid_flux[i-1] = liquid_flux[i] + Qmax;
                    
                    if (liquid_flux[i-1] < 0.0) {
                        liquid_flux[i-1] = 0.0;
                        liquid_flux[i] = liquid_flux[i-1] - Qmax;
                        if (liquid_flux[i] > 0.0) {
                            liquid_flux[i] = 0.0;
                        }
                    }
                } 
                else {
                    // 下层水向上流 - 限制下层通量
                    conduct_int[i] = 0.0;
                    liquid_flux[i] = liquid_flux[i-1] - Qmax;
                    if (liquid_flux[i] > 0.0) {
                        liquid_flux[i] = 0.0;
                    }
                }
            }
        }
        // 设置水通量方向指示符（用于平流热输送）
        if (liquid_flux[i] > 0.0) {
            FLOW[i] = 1.0;   // 水向下流动，热量向下输送
            EPSLON[i] = 0.0;
        } 
        else {
            FLOW[i] = 0.0;   // 水向上流动，热量向上输送
            EPSLON[i] = -1.0;
        }
    }
    // 处理表层节点
    if (liquid_flux[0] > 0.0) {
        FLOW[0] = 1.0;
        EPSLON[0] = 0.0;
    }
    else {
        FLOW[0] = 0.0;
        EPSLON[0] = -1.0;
    }
    // 地表冰层限制
    if (ice[0] > 0.0) {
        Qmax = (Wsat_node[0] - liq[0] - ice[0]) * dz_soil[0] / step_dt;
        if (Qmax < 0.0) {
            Qmax = 0.0;
        }
        if (-liquid_flux[Nsnow] > Qmax) {
            IFLAG = 1;
            conduct_int[Nsnow] = 0.0;
            liquid_flux[Nsnow] = -Qmax;
        }
    }
    // 如果进行了限制，二次调整
    if (IFLAG > 0) {
        for (i = 1; i < Nnode - 1; i++) {
            bool restrict_node = false;
            if (i < Nsnow) {
                restrict_node = true;
                Qmax = (Wsat_snow[i] - theta_liq[i] - theta_ice[i]) * dz_snow[i] / step_dt;      
            }
            else {
                j = i - Nsnow;
                Qmax = (Wsat_node[j] - liq[j] - ice[j]) * dz_soil[j] / step_dt;
                restrict_node = (ice[j] > 0.0);
            }
            Qmax = max(0.0, Qmax);
            if (restrict_node) {
                if (liquid_flux[i-1] - liquid_flux[i] > Qmax) {
                    if (liquid_flux[i] < 0.0) {
                        // 下层水向上流 - 限制下层通量
                        conduct_int[i] = 0.0;
                        liquid_flux[i] = liquid_flux[i-1] - Qmax;
                        if (liquid_flux[i] > 0.0) {
                            liquid_flux[i] = 0.0;
                            liquid_flux[i-1] = liquid_flux[i] + Qmax;
                            if (liquid_flux[i-1] < 0.0) {
								liquid_flux[i-1] = 0.0;
							}
                        }
                    } 
                    else {
                        // 上层水向下流 - 限制上层通量
                        conduct_int[i-1] = 0.0;
                        liquid_flux[i-1] = liquid_flux[i] + Qmax;
                        if (liquid_flux[i-1] < 0.0) {
                            liquid_flux[i-1] = 0.0;
                        }
                    }
                }
            }
        }
    }

    double adv_left = 0.0;
    double adv_right = 0.0;
    double ice_term = 0.0;
    double latent_term = 0.0;
    double liquid_term = 0.0;
    double trans_right = 0.0;   // 右侧界面传输系数
    double trans_left = 0.0;    // 左侧界面传输系数
    // ============================================================
    //     构建能量和水量状态向量
    // ============================================================
    for (i = 0, j = 0; i < Nnode; i++, j+=2) {
        if (i < Nsnow) {
            adv_right = CONST_RHOFW * CONST_CPFWICE * liquid_flux[i] + 
                        CONST_CPWV * vapor_flux[i];
            trans_right = kappa_int[i] + EPSLON[i] * adv_right;
            if (i == 0) {
                trans_left = 0.0;
                latent_term = vapor_flux[i];
            }
            else {
                adv_left = CONST_RHOFW * CONST_CPFWICE * liquid_flux[i-1] + 
                           CONST_CPWV * vapor_flux[i-1];
                trans_left = kappa_int[i-1] + FLOW[i-1] * adv_left;
                latent_term = vapor_flux[i-1] - vapor_flux[i];
            }
            // 单位体积内因冰量变化而释放或吸收潜热通量
            ice_term = CONST_RHOICE * CONST_LATICE * (theta_ice[i] - last_thtice[i]);
            // 构建右端残差项
            if (Nsnow == 1) {
                // 能量残差项
                mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (grnd_snow - (trans_right * 
                            (T[i] - T[i+1]) - CONST_LATVAP * vapor_flux[i])) * fact[i] - ice_term;   // [J/m3]
                // 水量残差项
                mat_RHS[j+1] = (theta_moist[i] - last_thtmoist[i]) - (flux_snow - (liquid_flux[i] + 
                                vapor_flux[i] / CONST_RHOFW)) * fact[i];
            }
            else if (i == 0) {
                // 能量残差项
                mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (grnd_snow - trans_right * (T[i] - T[i+1]) -
                             CONST_LATVAP * vapor_flux[i]) * fact[i] - ice_term;
                // 水量残差项
                mat_RHS[j+1] = (theta_moist[i] - last_thtmoist[i]) - (flux_snow - liquid_flux[i] - 
                                vapor_flux[i] / CONST_RHOFW) * fact[i];
            }
            else if (i < Nsnow - 1) {
                // 能量残差项
                mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (trans_left * (T[i-1] - T[i]) - trans_right * 
                            (T[i] - T[i+1]) + CONST_LATSUB * latent_term + AbsSnowLyr[i]) * fact[i] - ice_term;
                // 水量残差项
                mat_RHS[j+1] = (theta_moist[i] - last_thtmoist[i]) - (liquid_flux[i-1] - liquid_flux[i] + 
                               (vapor_flux[i-1] - vapor_flux[i]) / CONST_RHOFW) * fact[i];
            }
            else {
                // 能量残差项
                mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (trans_left * (T[i-1] - T[i]) - 
                             trans_right * (T[i] - T[i+1]) + CONST_LATSUB * (vapor_flux[i-1] - 
                             vapor_flux[i]) + AbsSnowLyr[i]) * fact[i] - ice_term;
                // 水量残差项
                mat_RHS[j+1] = (theta_moist[i] - last_thtmoist[i]) - (liquid_flux[i-1] - liquid_flux[i] + 
                               (vapor_flux[i-1] - vapor_flux[i]) / CONST_RHOFW) * fact[i];
            }
        }
        else {
            nidx = i - Nsnow;
            if (i < Nnode - 1) {
                adv_right = CONST_RHOFW * CONST_CPFWICE * liquid_flux[i] + 
                            CONST_CPWV * vapor_flux[i];
                trans_right = kappa_int[i] + EPSLON[i] * adv_right;
            } 
            else {
                trans_right = kappa_int[i]; // 底部零通量边界
            }
            // 上一层的水分通量和冰量对热输送的影响
            if (nidx == 0 && Nsnow == 0) {
                trans_left = 0.0;
            }
            else if (i == Nsnow) {
                if (cell->h2osfc > param.TOL_A) {
                    trans_left = kappa_int[i-1];
                    latent_term = vapor_flux[i];
                }
                else if (Nsnow > 0) {
                    adv_left = CONST_RHOFW * CONST_CPFWICE * liquid_flux[i-1] + 
                                                    CONST_CPWV * vapor_flux[i-1];
                    trans_left = kappa_int[Nsnow-1] + FLOW[i-1] * adv_left;
                    latent_term = coverage * vapor_flux[i-1] - vapor_flux[i];
                }
            }
            else {
                adv_left = CONST_RHOFW * CONST_CPFWICE * liquid_flux[i-1] +
                                                CONST_CPWV * vapor_flux[i-1];
                trans_left = kappa_int[i-1] + FLOW[i-1] * adv_left;
                latent_term = vapor_flux[i-1] - vapor_flux[i];
                liquid_term = liquid_flux[i-1] - liquid_flux[i];
            }
            // 单位体积内因冰量变化而释放或吸收潜热通量
            ice_term = CONST_RHOICE * CONST_LATICE * (ice[nidx] - last_ice[nidx]);
            // 构建右端残差项
            if (i == Nsnow) {
                if (cell->h2osfc > param.TOL_A || Nsnow > 0) {
                    // 能量残差项
                    mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - ((1.0 - coverage) * grnd_soil + 
                                 coverage * (AbsSnowLyr[i] + trans_left * (T[i-1] - T[i])) - trans_right *
                                 (T[i] - T[i+1]) - CONST_LATVAP * latent_term) * fact[i] - ice_term;
                    // 水量残差项
                    mat_RHS[j+1] = (moist[nidx] - last_moist[nidx]) - ((1.0 - coverage) * flux_soil + coverage *
                                   (liquid_flux[i-1] + vapor_flux[i-1] / CONST_RHOFW) - liquid_flux[i] - vapor_flux[i] /
                                    CONST_RHOFW - transp_sink[nidx] - lateral_flow[nidx]) * fact[i] - compress[nidx];
                }
                else {
                    // 能量残差项
                    mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (grnd_flux - trans_right * (T[i] - T[i+1]) - 
                                 CONST_LATVAP * vapor_flux[i]) * fact[i] - ice_term;
                    // 水量残差项
                    mat_RHS[j+1] = (moist[nidx] - last_moist[nidx]) - (flux_grnd - liquid_flux[i] - vapor_flux[i] /
                                    CONST_RHOFW - transp_sink[nidx] - lateral_flow[nidx]) * fact[i] - compress[nidx];
                }
            }
            else if (i < Nnode - 1) {
                // 能量残差项
                mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (trans_left * (T[i-1] - T[i]) - trans_right * 
                            (T[i] - T[i+1]) + CONST_LATVAP * latent_term) * fact[i] - ice_term;
                // 水量残差项
                mat_RHS[j+1] = (moist[nidx] - last_moist[nidx]) - (liquid_term + latent_term / CONST_RHOFW - 
                                transp_sink[nidx] - lateral_flow[nidx]) * fact[i] - compress[nidx];
            }
            else {
                // 能量残差项
                mat_RHS[j] = enthalpy[i] - last_enthalpy[i] - (trans_left * (T[i-1] - T[i]) + CONST_LATVAP * 
                             latent_term) * fact[i] - ice_term;
                // 水量残差项
                mat_RHS[j+1] = (moist[nidx] - last_moist[nidx]) - (liquid_term + latent_term / CONST_RHOFW - 
                                transp_sink[nidx] - lateral_flow[nidx]) * fact[i] - compress[nidx];         
            }
        }
    }

    return (0);
}