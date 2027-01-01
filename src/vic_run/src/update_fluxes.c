/******************************************************************************
* @section DESCRIPTION
*
* This routine initializes the fluxes for each cell in the grid. It sets the
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief    This routine initializes roughness lengths and 
*           forcing heights for each cell in the grid.
******************************************************************************/
int
update_fluxes(double             step_dt,
              force_data_struct *force,
              energy_bal_struct *energy,
              cell_data_struct  *cell,
              snow_data_struct  *snow,
              soil_con_struct   *soil_con,
              veg_var_struct    *veg_var,
              veg_lib_struct    *veg_lib)
{
    extern option_struct options;
    extern parameters_struct param;
    int    ErrorFlag;
    size_t i, nidx;
    size_t Nsnow = snow->Nsnow;
    size_t Nnode = cell->Nnode;

    /********************************
       Updata surface temperature
    ********************************/
    double coverage = snow->coverage;
    double pressure = force->pressure;
    double Tfoliage = energy->Tfoliage;
    double frac_h2o = cell->frac_h2o;
    double h2osfc_T = cell->h2osfc_T;
    double *T = energy->T;
    double *fact = energy->fact;
    double *moist = cell->moist;
    double *soil_T = cell->soil_T;
    double *pack_T = snow->pack_T;
    double *zc_snow = snow->zc_snow;
    double *dz_snow = snow->dz_snow;
	double *dz_soil = soil_con->dz_soil;
    double *zc_soil = soil_con->zc_soil;
    double *dtheta_dT = energy->dtheta_dT;
    double *theta_moist = snow->theta_moist;
    double *dtheta_dwat = snow->dtheta_dwat;
    double *dFracLiq_dT = energy->dFracLiq_dT;
    double *total_matric = cell->total_matric;

    /********************************
      Update surface temperature
    ********************************/
    if (Nsnow > 0) {
        if (frac_h2o > param.TOL_A) {
            energy->Tgrnd = (1.0 - coverage) * soil_T[0] + frac_h2o * h2osfc_T + coverage * pack_T[0];
        } 
        else {
            energy->Tgrnd = (1.0 - coverage) * soil_T[0] + coverage * pack_T[0];
        }
    }
    else {
        if (frac_h2o > 0.0) {
            energy->Tgrnd = (1.0 - frac_h2o) * soil_T[0] + frac_h2o * h2osfc_T;
        } 
        else {
            energy->Tgrnd = soil_T[0];
        }
    }

    // 更新温度数组
    for (i = 0; i < Nnode; i++) {
        if (i < Nsnow) {
            T[i] = pack_T[i];
        }
        else {
            nidx = i - Nsnow;
            T[i] = soil_T[nidx];
        }
    }

    // 预计算固定的时间步长系数
    size_t tmp_Nsnow = Nsnow;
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
    
    /********************************
      Liquid head and its derivative
    ********************************/
    double tmp_T = 0.0;
    double tmp_tkfrz = 0.0;
    for (i = 0; i < Nnode; i++) {
        if (i < Nsnow) {
            tmp_T = pack_T[i];
            tmp_tkfrz = CONST_TKFRZ;
        }
        else if (i == Nsnow && cell->h2osfc > param.TOL_A) {
            tmp_T = cell->h2osfc_T;
            tmp_tkfrz = CONST_TKFRZ;
        }
        else {
            nidx = i - Nsnow;
            tmp_T = soil_T[nidx];
            tmp_tkfrz = calc_tkfrz(total_matric[nidx], NULL);
        }
        if (tmp_T < tmp_tkfrz) {
            if (i < Nsnow) {
                dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, tmp_T, 0.0);
                dtheta_dT[i] = dFracLiq_dT[i] * theta_moist[i];
            }
            else if (i == Nsnow && cell->h2osfc > param.TOL_A) {
                dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, tmp_T, 0.0);
                dtheta_dT[i] = dFracLiq_dT[i] * cell->h2osfc;
            }
            else {
                dtheta_dT[i] = SoilWaterRetentionCurve(DW_DT_FLAG, nidx, 0.0,
                                                       0.0, tmp_T, soil_con);
                dFracLiq_dT[i] = dtheta_dT[i] / moist[nidx];
            }
        }
        else {
            dtheta_dT[i] = 0.0;
            dFracLiq_dT[i] = 0.0;
        }
        
        // 计算液态水压力水头和导数
        if (i < Nsnow) {
            dtheta_dwat[i] = SnowFreezingCurve(SNOWLIQ_FLAG, pack_T[i], 0.0);
        }
        else if (i == Nsnow && cell->h2osfc > param.TOL_A) {
            dtheta_dwat[i] = SnowFreezingCurve(SNOWLIQ_FLAG, cell->h2osfc_T, 0.0);
        }
        else {
            LiquidHead(nidx, dtheta_dT[i], cell, soil_con);
        }
    }

    /********************************
      Calculate active layer depth
    ********************************/
    if (options.ACTIVE_LAYER) {
        ActiveLayer(cell, soil_con);
    }

    /**********************************
      Compute psychrometric variables
    **********************************/
    if (cell->IS_VEG) {
        if (Tfoliage > CONST_TKFRZ) {
            energy->LatentVapOver = CONST_LATVAP;
            energy->FrozenOver = false;
        }
        else {
            energy->LatentVapOver = CONST_LATSUB;
            energy->FrozenOver = true;
        }
    }
    // 假设只有当liq[0] = 0.0 时发生升华
    if ((cell->ice[0] > 0.0 && energy->Tgrnd < CONST_TKFRZ) || cell->IS_GLAC) {
        energy->LatentVapGrnd = CONST_LATSUB;
        energy->FrozenGrnd = true;
    }
    else {
        energy->LatentVapGrnd = CONST_LATVAP;
        energy->FrozenGrnd = false;
    }
    /*****************************
      Compute surface resistance
    *****************************/
    compute_soil_resis(coverage, 
                       cell, soil_con);

    /***************************************
      Compute layer thermal properties
    ***************************************/
    prepare_full_energy(pressure, 
                        cell, energy,
                        snow, soil_con);

    /***************************************
      Compute the hydraulic conductivity
    ***************************************/
    calc_liquid_fluxes(energy, cell, 
                       snow, soil_con);

    /***************************************
      Compute the vapor flux between nodes
    ***************************************/
    calc_vapor_fluxes(pressure, energy, cell, 
                      snow, soil_con);
    
    /**********************************
      Bare ground surface energy flux
    **********************************/
    ErrorFlag = func_surf_energy_bal(force,
                                     energy,
                                     cell, snow);

    if (ErrorFlag == ERROR) {
        return (ERROR);
    }

    /**********************************
      Vegetation surface energy flux
    **********************************/
    if (cell->IS_VEG || cell->IS_URBAN) {
        ErrorFlag = func_canopy_energy_bal(step_dt, force,
                                           energy, cell, 
                                           snow, soil_con,
                                           veg_var, veg_lib);

        if (ErrorFlag == ERROR) {
            return (ERROR);
        }
    }

    /************************************
      Compute plant transpiration sink
    ************************************/
    if (cell->IS_VEG || cell->IS_URBAN) {
        calc_transp_sink(cell, soil_con, veg_var);
    }

    /********************************************************
      Compute Runoff, Baseflow, and Soil Moisture Transport
    ********************************************************/
    snow_hydrology(step_dt, force,
                   energy, cell, 
                   snow, soil_con);
    /* 计算进入土层表面的水量 */
    // pack_comb: 薄雪层合并中pack_liq导致的表面积水[mm]
    // snow_outflow：流出雪层的水[mm/s]
    // soil_inflow: 裸土区流入的水[mm/s]
    double soil_inflow = (snow->pack_comb / step_dt + 
                          snow->snow_outflow + cell->soil_inflow) / MM_PER_M; // 转换为m/s
    cell->soil_inflow = soil_inflow;

    ErrorFlag = runoff(step_dt, soil_inflow, energy, cell, soil_con);

    cell->baseflow += snow->glac_excess;
    
    return (0);
}