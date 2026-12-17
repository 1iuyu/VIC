/******************************************************************************
* @section DESCRIPTION
*
* This routine computes all surface fluxes, and solves the snow accumulation
* and ablation algorithm. Solutions are for the current snow band and
* vegetation type.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief        This routine computes all surface fluxes.
******************************************************************************/
int
surface_fluxes(double             step_dt,
               force_data_struct *force,
               energy_bal_struct *energy,
               cell_data_struct  *cell,
               snow_data_struct  *snow,
               soil_con_struct   *soil_con,
               veg_var_struct    *veg_var,
               veg_lib_struct    *veg_lib)
{
    extern parameters_struct param;
    extern option_struct options;
    int    ErrorFlag;
    
    // Structures holding values for current iteration
    cell_data_struct  iter_cell;
    energy_bal_struct iter_energy;
    veg_var_struct    iter_veg_var;
    snow_data_struct  iter_snow;
    const double maxTempInc = 10.0; // Maximum temperature increment (K)
    const double maxPsiInc = 10.0;   // Maximum matric(ψ) increment (m)
    const double maxSnowLiqInc = 0.05;
    double fScale[MAX_STATES] = {0};
    double xScale[MAX_STATES] = {0};
    double shortwave_dir[MAX_SWBANDS] = {0};
    double shortwave_dfs[MAX_SWBANDS] = {0};

    /*******************************************
       Set-up sub-time step controls
    *******************************************/
    size_t iter = 0;
    size_t nidx;
    size_t i, j, k;
    size_t col, row;
    size_t jmin, jmax;
    size_t Nnode = cell->Nnode;
    size_t Nstate = Nnode * 2;
    double time_accum = 0.0;
    double iter_dt = step_dt;
    double shortwave = force->shortwave;

    /**************************************
      计算直射和漫射辐射通量
    **************************************/
    shortwave_dir[BAND_VIS] = shortwave * param.RAD_DIR_F * param.RAD_VIS_F;                 // 直射-可见光
    shortwave_dir[BAND_NIR] = shortwave * param.RAD_DIR_F * (1.0 - param.RAD_VIS_F);         // 直射-近红外
    shortwave_dfs[BAND_VIS] = shortwave * (1.0 - param.RAD_DIR_F) * param.RAD_VIS_F;         // 漫射-可见光
    shortwave_dfs[BAND_NIR] = shortwave * (1.0 - param.RAD_DIR_F) * (1.0 - param.RAD_VIS_F); // 漫射-近红外

    /*******************************
      Advected heat flux from Prec
    *******************************/
    AdvectedEnergy(force, energy, 
                   cell, veg_var);
    
    /*******************************
      Update surface water fraction
    *******************************/
    calc_surf_water(step_dt, cell,
                    snow, soil_con);
                    
    /***************************
      Surface shortwave albedo
    ***************************/
    surface_albedo(step_dt, force, 
                   energy, 
                   cell, snow, 
                   soil_con, 
                   veg_var, veg_lib);

    /***************************
      Surface radiative fluxes
    ***************************/
    surface_radiation(shortwave_dir,
                      shortwave_dfs,
                      energy, cell,
                      snow, veg_var);

    /******************************
      Compute longwave emissivity
    ******************************/
    surface_emissivity(energy, cell,
                       snow, veg_var);
                  
    /**************************************************
       Begin iterative solution of surface fluxes
    **************************************************/
    do {
        // 将当前迭代的结构体值赋给临时结构体
        iter_cell = (*cell);
        iter_energy = (*energy);
        iter_veg_var = (*veg_var);
        iter_snow = (*snow);
        
        // 每个新的子时间步都需要重新计算初始残差
        bool FIRST_RESID = true;
        bool RESTART_SUB = false;

        iter_energy.energy_flag = false;
        iter_energy.moist_flag = false;
        iter = 0;
        int IPIV[MAX_STATES] = {0};
        double grad[MAX_STATES] = {0};
        double mat_RHS[MAX_STATES] = {0};
        double mat_state[MAX_STATES] = {0};
        double mat_moist[MAX_SOILS] = {0};

        // 尝试找到一个可接受的步长
        while (!iter_energy.energy_flag || !iter_energy.moist_flag) {

            double mat_LHS[MAX_STATES*LAPACK_LDAB] = {0};

            // 检查状态变量是否合理
            ErrorFlag = cheak_err(&iter_energy, &iter_cell,
                                  &iter_snow, soil_con, 
                                  &iter_veg_var);

            if (ErrorFlag == ERROR) {
                return (ERROR);
            }

            for (i = 0, j = 0; i < Nnode; i++, j+=2) {
                if (i < iter_snow.Nsnow) {
                    mat_state[j] = iter_snow.pack_T[i];
                    mat_state[j+1] = iter_snow.theta_moist[i];
                }
                else {
                    nidx = i - iter_snow.Nsnow;
                    mat_moist[nidx] = iter_cell.moist[nidx];
                    mat_state[j] = iter_cell.soil_T[nidx];
                    mat_state[j+1] = iter_cell.total_matric[nidx];
                }
            }

            /************************************
               Update residual vector
            ************************************/
            if (FIRST_RESID) {
                update_fluxes(iter_dt, force,
                             &iter_energy, 
                             &iter_cell,
                             &iter_snow, soil_con,
                             &iter_veg_var, veg_lib);

                // 计算残差向量
                ErrorFlag = calc_resid_vec(iter_dt, mat_RHS,
                                          &iter_energy,
                                          &iter_cell,
                                          &iter_snow,
                                          soil_con);

                if (ErrorFlag == ERROR) {
                    return (ERROR);
                }

                FIRST_RESID = false;
            }

            /**********************************************
                Solve Energy Balance Components
            **********************************************/
            ErrorFlag = calc_Jacob_mat(iter_dt, mat_LHS,
                                       &iter_energy,
                                       &iter_cell,
                                       &iter_snow, soil_con);

            if (ErrorFlag == ERROR) {
                return (ERROR);
            }

            /*******************************************************
                Scale residual and Jacobian before Newton solve
            *******************************************************/
            for (i = 0, j = 0; i < Nnode; i++, j+=2) {
                // Energy equation
                fScale[j] = 1.0e-6;
                xScale[j] = 1.0;
                // Water equation
                fScale[j+1] = 1000.0;
                xScale[j+1] = 10.0;
            }

            /* Scale RHS: R_s = F * R */
            double fOld = 0.0;
            for (i = 0; i < Nstate; i++) {
                mat_RHS[i] *= fScale[i];
                fOld += 0.5 * mat_RHS[i] * mat_RHS[i];
            }

            /* Scale band Jacobian: J_s = F * J * X */
            for (col = 0; col < Nstate; col++) {
                jmin = (col > LAPACK_KU) ? col - LAPACK_KU : 0;
                jmax = min(Nstate - 1, col + LAPACK_KL);
                for (row = jmin; row <= jmax; row++) {
                    k = get_band_idx(row, col);
                    mat_LHS[k] *= fScale[row] * xScale[col];
                }
            }

            // 计算函数向量的梯度
            calc_gradient(mat_LHS, mat_RHS, grad, Nstate);

            /* Solve: J_s * delta_y = -R_s */
            for (i = 0; i < Nstate; i++) {
                mat_RHS[i] = -mat_RHS[i];
            }

            // 调用LAPACK函数求解线性方程组
            int info = LAPACKE_dgbsv(LAPACK_COL_MAJOR, Nstate,
                                     LAPACK_KL, LAPACK_KU, 1, 
                                     mat_LHS, LAPACK_LDAB, IPIV, mat_RHS, Nstate);

            if (info != 0) {
                return (ERROR);
            }

            // 限制温度和水量增量
            for (i = 0, j = 0; i < Nnode; i++, j+=2) {
                if (i < iter_snow.Nsnow) {
                    if (fabs(mat_RHS[j]) > maxTempInc) {
                        mat_RHS[j] = copysign(maxTempInc, mat_RHS[j]);
                    }
                    if (fabs(mat_RHS[j+1]) > maxSnowLiqInc) {
                        mat_RHS[j+1] = copysign(maxSnowLiqInc, mat_RHS[j+1]);
                    }
                }
                else {
                    if (fabs(mat_RHS[j]) > maxTempInc) {
                        mat_RHS[j] = copysign(maxTempInc, mat_RHS[j]);
                    }
                    if (fabs(mat_RHS[j+1]) * xScale[j+1] > maxPsiInc) {
                        mat_RHS[j+1] = copysign(maxPsiInc, mat_RHS[j+1]);
                    }
                }
            }

            // 计算初始斜率
            double slopeInit = 0.0;
            for (i = 0; i < Nstate; i++) {
                slopeInit += grad[i] * mat_RHS[i];
            }

            // Scale solution: X_s = X * X_scale
            for (i = 0; i < Nstate; i++) {
                mat_RHS[i] *= xScale[i];
            }

            // 检查不合理增量，压力水头增量过大且会越过饱和
            bool bad_increment = false;
            for (i = 0, j = 0; i < Nnode; i++, j+=2) {
                if (i < iter_snow.Nsnow) {
                    continue;
                }
                nidx = i - iter_snow.Nsnow;
                if (iter_cell.total_matric[nidx] + mat_RHS[j+1] > 0.0 &&
                    mat_RHS[j+1] > 1.0 && iter_cell.total_matric[nidx] < 0.0) {
                    bad_increment = true;
                    break;
                }
            }

            if (bad_increment) {
                if (iter_dt > (SEC_PER_DAY / MAX_SUBDAILY_STEPS_PER_DAY)) {
                    RESTART_SUB = true;
                    break;
                } 
                else {
                    // 已达最小步长，无法再减半：强制收敛并继续
                    iter_energy.energy_flag = true;
                    iter_energy.moist_flag = true;
                    break;
                }
            }

            /**********************************************
                Physical constraints and line search
            **********************************************/
            ErrorFlag = physical_constraints(Nstate, iter_dt, 
                                             fOld, slopeInit,
                                             fScale, mat_RHS,
                                             mat_state, force, 
                                             &iter_energy, 
                                             &iter_cell, &iter_snow,
                                             soil_con,
                                             &iter_veg_var, veg_lib);

            if (ErrorFlag == ERROR) {
                if (iter_dt > (SEC_PER_DAY / MAX_SUBDAILY_STEPS_PER_DAY)) {
                    // 线搜索失败，申请时间步长减半
                    RESTART_SUB = true;
                    break;
                } 
                else {
                    // 已达到最小时间步长，强制收敛并继续
                    iter_energy.energy_flag = true;
                    iter_energy.moist_flag = true;
                    break;
                }
            }
            else {
                // 线搜索成功
                FIRST_RESID = false;
            }

            /**********************************************
                Check convergence
            **********************************************/
            double diff_t = 0.0;
            double diff_q = 0.0;
            double diff_m = 0.0;
            double max_energy = 0.0;
            double max_moist = 0.0;
            double max_matric = 0.0;
            // 检查最大变化量
            for (i = 0, j = 0; i < Nnode; i++, j+=2) {
                if (i < iter_snow.Nsnow) {
                    diff_t = iter_snow.pack_T[i] - mat_state[j];
                    diff_q = iter_snow.theta_moist[i] - mat_state[j+1];
                    // 记录雪层最大值
                    max_energy = max(max_energy, fabs(diff_t));
                    max_moist = max(max_moist, fabs(diff_q));
                }
                else {
                    nidx = i - iter_snow.Nsnow;
                    diff_t = iter_cell.soil_T[nidx] - mat_state[j];
                    max_energy = max(max_energy, fabs(diff_t));
                    
                    // 迭代前后都是非饱和节点：采用总含水量变化判断
                    if (mat_state[j+1] < 0.0 && iter_cell.total_matric[nidx] < 0.0) {
                        diff_m = iter_cell.moist[nidx] - mat_moist[nidx];
                        max_moist = max(max_moist, fabs(diff_m));
                    }
                    else {
                        // 饱和节点或跨越饱和状态的节点：采用压力水头变化判断
                        diff_m = iter_cell.total_matric[nidx] - mat_state[j+1];
                        max_matric = max(max_matric, fabs(diff_m));
                    }
                }
            }

            // 检查是否收敛
            if (max_energy < 0.01 && max_moist < 0.001 && max_matric < 0.01) {
                iter_energy.energy_flag = true;
                iter_energy.moist_flag = true;
            }

            iter++;

            // 迭代次数控制
            if (iter >= param.MAX_ITER_OVER) {
                if (iter_dt > (SEC_PER_DAY / MAX_SUBDAILY_STEPS_PER_DAY)) {
                    // Newton 迭代超限，申请时间步长减半
                    RESTART_SUB = true;
                    break;
                }
                else {
                    // 已达到最小时间步长，强制收敛并继续
                    iter_energy.energy_flag = true;
                    iter_energy.moist_flag = true;
                    // 回滚到上一次成功的状态，跳过本次失败的试算状态
                    if (options.CONTINUEONERROR) {
                        RESTART_SUB = false;
                        iter_cell = (*cell);
                        iter_energy = (*energy);
                        iter_veg_var = (*veg_var);
                        iter_snow = (*snow);
                        time_accum = step_dt;
                    }
                }
            }
        }

        /**********************************************
            Restart current substep if necessary
        **********************************************/
        if (RESTART_SUB) {
            iter_dt *= 0.5;
            iter = 0;
            // 不提交本次失败的试算状态
            // 直接进入下一轮 do，重新从原始状态初始化
            continue;         
        }

        // Update the original structures with the 
        // converged values from the last iteration.
        (*cell) = iter_cell;
        (*energy) = iter_energy;
        (*veg_var) = iter_veg_var;
        (*snow) = iter_snow;

        // 应用最终相变
        apply_phase_change(iter_dt, step_dt,
                           force, energy,
                           cell, snow, 
                           veg_var, soil_con);
                           
        time_accum += iter_dt;
        /* 保存当前子时间步结束状态 */
        update_last_state(energy, cell, snow);
        
    }
    while(time_accum < step_dt);

    return (0);
}