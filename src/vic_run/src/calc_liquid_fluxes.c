/******************************************************************************
 * @section DESCRIPTION
 *
 * This subroutine calculates the liquid water fluxes between snow/soil 
 * layers and between adjacent layers, and computes the derivatives of 
 * these fluxes with respect to the state variables.
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    Calculate liquid water fluxes between snow/soil layers and
 *           adjacent layers, together with their derivatives.
 *****************************************************************************/
void
calc_liquid_fluxes(energy_bal_struct *energy,
                   cell_data_struct  *cell,
                   snow_data_struct  *snow,
                   soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    extern option_struct     options;
    const double MaxResidual = 0.02;   // Maximum residual water content
    const double ResidualFactor = 0.75;
    const double MinPore = 1.0e-8;
    /* Initialize variables */
    size_t i, nidx;
    size_t Nsoil = cell->Nsoil;
    size_t Nsnow = snow->Nsnow;
    const double ice_param = -6.0;
    double dzp, zdn, zdp;
    double relSatMP = 0.0;
    double conduct_mp;
    double dTKdK_left = 0.0;
    double dTKdK_right = 0.0;
    double dimped_dT, dimped_dliq;
    double dTK_dpsi_noice;
    double dmacro_dliq, dmacro_dpsi, dmacro_dT;
    double dmicro_dT, dmicro_dpsi;
    double dCdQ_left, dCdQ_right;
    double dCdT_left, dCdT_right;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double frac_ice[MAX_SOILS] = {0};
    double dhdT_snow[MAX_SNOWS] = {0};
    double dhdQ_snow[MAX_SNOWS] = {0};
    double *VG_airin = snow->VG_airin;
    double *VG_satcut = snow->VG_satcut;
    double *Ksat_snow = snow->Ksat_snow;
    double *Wsat_snow = snow->Wsat_snow;
    double *Wpwp_snow = snow->Wpwp_snow;
    double *theta_liq = snow->theta_liq;
    double *matric = cell->matric;
    double *matric_snow = snow->matric_snow;
    double *VG_alpha = snow->VG_alpha;
    double *VG_mpar = snow->VG_mpar;
    double *VG_expt = snow->VG_expt;
    double *dWdQ_left = energy->dWdQ_left;
    double *dWdQ_right = energy->dWdQ_right;
    double *dWdE_left = energy->dWdE_left;
    double *dWdE_right = energy->dWdE_right;
    double *Wmac_node = soil_con->Wmac_node;
    double *Wsat_node = soil_con->Wsat_node;
    double *Wpwp_node = soil_con->Wpwp_node;
    double *Ksat_node = soil_con->Ksat_node;
    double *Kmac_node = soil_con->Kmac_node;
    double *dconduct_dwat = snow->dconduct_dwat;
    double *dtheta_dwat = snow->dtheta_dwat;
    double *zc_snow = snow->zc_snow;
    double *Zsum_snow = snow->Zsum_snow;
    double *zc_soil = soil_con->zc_soil;
    double *Zsum_soil = soil_con->Zsum_soil;
    double *conductivity = energy->conductivity;
    double *conduct_int = energy->conduct_int;
    double *liquid_flux = energy->liquid_flux;
    double *soil_imped = cell->soil_imped;
    double *dtheta_dT = energy->dtheta_dT;
    double *dtheta_dpsi = cell->dtheta_dpsi;
    double *dconduct_dT = energy->dconduct_dT;
    double *dconduct_dpsi = cell->dconduct_dpsi;
    double *dpsi_dpsi0 = cell->dpsi_dpsi0;
    double *dLiqpsi_dT = cell->dLiqpsi_dT;

    // 雪层液态水通量
    double dSe_dT = 0.0;
    double dSe_dwat = 0.0;
    for (i = 0; i < Nsnow; i++) {
        double theta_range = Wsat_snow[i] - Wpwp_snow[i];
        // Derivatives of saturated water content
        double dThetaSat_dT = dtheta_dT[i];
        double dThetaSat_dwat = -(1.0 - dtheta_dwat[i]);
        // Derivatives of residual water content
        double dWpwp_dT = 0.0;
        double dWpwp_dwat = 0.0;
        // Residual water content is controlled by liquid water
        double wpwp_liq = ResidualFactor * max(theta_liq[i], 0.0);
        // Saturation constraint
        double wpwp_limit = max(Wsat_snow[i] - MinPore, 0.0);

        // Apply the same active-branch logic as the Wpwp_snow calculation
        if (wpwp_limit <= MaxResidual + param.TOL_B &&
            wpwp_limit <= wpwp_liq + param.TOL_B) {
            if (Wsat_snow[i] > MinPore) {
                dWpwp_dT   = dThetaSat_dT;
                dWpwp_dwat = dThetaSat_dwat;
            }
        }
        else if (MaxResidual <= wpwp_liq + param.TOL_B &&
                 MaxResidual <= wpwp_limit + param.TOL_B) {
            dWpwp_dT   = 0.0;
            dWpwp_dwat = 0.0;
        }
        else if (theta_liq[i] > 0.0) {
            dWpwp_dT   = ResidualFactor * dtheta_dT[i];
            dWpwp_dwat = ResidualFactor * dtheta_dwat[i];
        }
        else {
            dWpwp_dT   = 0.0;
            dWpwp_dwat = 0.0;
        }

        // Dry snow: no matrix liquid water transport
        if (theta_range <= 1.0e-10) {
            matric_snow[i] = -1.0e6;
            conductivity[i] = 0.0;
            dconduct_dT[i] = 0.0;
            dconduct_dwat[i] = 0.0;
            dhdT_snow[i] = 0.0;
            dhdQ_snow[i] = 0.0;
            continue;
        }

        relSatMP = (theta_liq[i] - Wpwp_snow[i]) / theta_range;

        if (relSatMP <= 1.0e-10) {
            matric_snow[i]   = -1.0e6;
            conductivity[i]  = 0.0;
            dconduct_dT[i]   = 0.0;
            dconduct_dwat[i] = 0.0;
            dhdT_snow[i]     = 0.0;
            dhdQ_snow[i]     = 0.0;
            continue;
        }

        // Saturated snow: pressure head is limited by air entry pressure
        double Se_satcut = min(1.0, max(VG_satcut[i], 1.0e-10)); 
        if (relSatMP >= Se_satcut - 1.0e-10) {
            matric_snow[i] = -VG_airin[i];
            conductivity[i] = Ksat_snow[i];
            dconduct_dT[i] = 0.0;
            dconduct_dwat[i] = 0.0;
            dhdT_snow[i] = 0.0;
            dhdQ_snow[i] = 0.0;
            continue;
        }

        // Effective saturation derivatives
        dSe_dT = (dtheta_dT[i] - relSatMP * dThetaSat_dT - 
                    (1.0 - relSatMP) * dWpwp_dT) / theta_range;;
        dSe_dwat = (dtheta_dwat[i] - relSatMP * dThetaSat_dwat - 
                    (1.0 - relSatMP) * dWpwp_dwat) / theta_range;
        // Inverse van Genuchten equation with Ippisch correction
        double A = pow(VG_satcut[i] / relSatMP, 1.0 / VG_mpar[i]);
        double C = A - 1.0;
        matric_snow[i] = -pow(C, 1.0 / VG_expt[i]) / VG_alpha[i];

        // Derivative of matric potential with respect to Se
        double dh_dSe = A / (VG_alpha[i] * VG_mpar[i] * VG_expt[i] * relSatMP) *
                        pow(C, 1.0 / VG_expt[i] - 1.0);

        dhdT_snow[i] = dh_dSe * dSe_dT;
        dhdQ_snow[i] = dh_dSe * dSe_dwat;

        // Mualem relative hydraulic conductivity
        double inner = 1.0 - pow(1.0 - pow(relSatMP, 1.0 / VG_mpar[i]), VG_mpar[i]);
        double rel_conduct = sqrt(relSatMP) * inner * inner;

        // Derivative of relative hydraulic conductivity
        double dkr_dSe = 0.5 * inner * inner / sqrt(relSatMP) +
                         2.0 * sqrt(relSatMP) * inner *
                         pow(1.0 - pow(relSatMP, 1.0 / VG_mpar[i]), VG_mpar[i] - 1.0) *
                         pow(relSatMP, 1.0 / VG_mpar[i] - 1.0);

        conductivity[i] = Ksat_snow[i] * rel_conduct;
        dconduct_dT[i] = Ksat_snow[i] * dkr_dSe * dSe_dT;
        dconduct_dwat[i] = Ksat_snow[i] * dkr_dSe * dSe_dwat;
    }

    // 计算冻土导致的不透水率
    for (i = 0; i < Nsoil; i++) {
        nidx = Nsnow + i;
        double ice_equiv = ice[i] * (CONST_RHOICE / CONST_RHOFW);
        double denom = liq[i] + ice_equiv - Wpwp_node[i];
        if (denom > 1.0e-10) {  // 防止除零
            frac_ice[i] = min(1.0, ice_equiv / denom);
            // derivative of ice impedance factor with respect to temperature
            dimped_dT = log(10.0) * (-ice_param) * soil_imped[i] * dtheta_dT[nidx] / denom;
            dimped_dliq = log(10.0) * (-ice_param) * soil_imped[i] / denom;
        }
        else {
            frac_ice[i] = 0.0;  // 极端干燥情况（无可流动水）
            dimped_dT = 0.0;
            dimped_dliq = 0.0;
        }
        soil_imped[i] = pow(10.0, frac_ice[i] * ice_param);
        double conduct_noice = SoilWaterRetentionCurve(CONDUCT_FLAG, i, 0.0,
                                                       matric[i], 0.0, soil_con);
        
        // derivative for macropores
        if (liq[i] > Wmac_node[i] && liq[i] < Wsat_node[i]) {
            double relSatMP = (liq[i] - Wmac_node[i]) / (Wsat_node[i] - Wmac_node[i]);
            conduct_mp = (Kmac_node[i] - Ksat_node[i]) * pow(relSatMP, param.SOIL_EXPMAC);
            dmacro_dliq = ((Kmac_node[i] - Ksat_node[i]) / (Wsat_node[i] - Wmac_node[i])) * 
                            param.SOIL_EXPMAC * pow(relSatMP, param.SOIL_EXPMAC - 1.0);
            dmacro_dpsi = dmacro_dliq * dtheta_dpsi[i];
            dmacro_dT = dmacro_dliq * dtheta_dT[nidx];
        }
        else {
            conduct_mp = 0.0;
            dmacro_dliq = 0.0;
            dmacro_dpsi = 0.0;
            dmacro_dT = 0.0;
        }
        // derivative for micropores
        if (ice[i] > 1.0e-12) {
            dTK_dpsi_noice = SoilWaterRetentionCurve(DK_DPSI_FLAG, i, 0.0, 
                                                     matric[i], 0.0, soil_con);
            dmicro_dT = dLiqpsi_dT[i] * dTK_dpsi_noice;
            dmicro_dpsi = conduct_noice * dimped_dliq * dtheta_dpsi[i] +
                                    dTK_dpsi_noice * soil_imped[i];
        }
        else {
            dmicro_dT = 0.0;
            dmicro_dpsi = SoilWaterRetentionCurve(DK_DPSI_FLAG, i, 0.0, 
                                                  matric[i], 0.0, soil_con);
        }
        
        // combine matric derivatives
        dconduct_dpsi[i] = dmicro_dpsi + dmacro_dpsi;

        // combine temperature derivatives
        dconduct_dT[nidx] = conduct_noice * dimped_dT + dmicro_dT * soil_imped[i] + dmacro_dT;
        
        // 修正冻土导致的不透水性
        conductivity[nidx] = conduct_mp + soil_imped[i] * conduct_noice;
    }
    
    // 计算层间调和平均传导系数
    size_t Nnode = cell->Nnode;
    for (i = 0; i < Nnode - 1; i++) {
        // Calculates liquid moisture flux between snow nodes
        if (i < Nsnow) {
            dzp = zc_snow[i+1] - zc_snow[i];
            zdn = Zsum_snow[i] - zc_snow[i];
            zdp = zc_snow[i+1] - Zsum_snow[i];
        }
        else {
            nidx = i - Nsnow;
            dzp = zc_soil[nidx+1] - zc_soil[nidx];
            zdn = Zsum_soil[nidx] - zc_soil[nidx];          /* 界面上节点距离 */
            zdp = zc_soil[nidx+1] - Zsum_soil[nidx];        /* 界面到下节点距离 */
        }

        double denom = conductivity[i] * zdp + conductivity[i+1] * zdn;
        
        if (denom > 1.0e-30) {
            conduct_int[i] = conductivity[i] * conductivity[i+1] / denom;
            dTKdK_left = conductivity[i+1] * conductivity[i+1] * zdn / (denom * denom);
            dTKdK_right = conductivity[i] * conductivity[i] * zdp / (denom * denom);
        }
        else {
            conduct_int[i] = 0.0;
            dTKdK_left = 0.0;
            dTKdK_right = 0.0;
        }

        // Interface liquid water flux
        double head_diff = 0.0;
        if (i < Nsnow) {
            if (i < Nsnow - 1) {
                head_diff = matric_snow[i] - matric_snow[i+1] + dzp;
            }
            else if (i == Nsnow - 1) {
                head_diff = matric_snow[i] - matric[0] + dzp;
            }
        }
        else {
            head_diff = matric[nidx] - matric[nidx+1] + dzp;
        }
        liquid_flux[i] = conduct_int[i] * head_diff;

        // Derivatives of interface conductivity
        if (i < Nsnow) {
            dCdT_left = dTKdK_left * dconduct_dT[i];
            dCdT_right = dTKdK_right * dconduct_dT[i+1];
            if (i < Nsnow - 1) {
                dCdQ_left = dTKdK_left * dconduct_dwat[i];
                dCdQ_right = dTKdK_right * dconduct_dwat[i+1];
                // Flux derivatives with respect to temperature
                dWdE_left[i] = dCdT_left * head_diff + conduct_int[i] * dhdT_snow[i];
                dWdE_right[i] = dCdT_right * head_diff - conduct_int[i] * dhdT_snow[i+1];
                // Flux derivatives with respect to total water content
                dWdQ_left[i] = dCdQ_left * head_diff + conduct_int[i] * dhdQ_snow[i];
                dWdQ_right[i] = dCdQ_right * head_diff - conduct_int[i] * dhdQ_snow[i+1];
            }
            else if (i == Nsnow - 1) {
                dCdQ_left = dTKdK_left * dconduct_dwat[i];
                dCdQ_right = dTKdK_right * dconduct_dpsi[0];

                // Flux derivatives with respect to temperature
                dWdE_left[i] = dCdT_left * head_diff + conduct_int[i] * dhdT_snow[i];
                dWdE_right[i] = dCdT_right * head_diff - conduct_int[i] * dLiqpsi_dT[0];

                // Flux derivatives with respect to total water content
                dWdQ_left[i] = dCdQ_left * head_diff + conduct_int[i] * dhdQ_snow[i];
                dWdQ_right[i] = (dCdQ_right * head_diff - conduct_int[i]) * dpsi_dpsi0[0];
            }
        }
        else if (i < Nnode - 1) {
            // 界面导水率对左侧/右侧基质吸力的导数
            dCdQ_left  = dTKdK_left  * dconduct_dpsi[nidx];
            dCdQ_right = dTKdK_right * dconduct_dpsi[nidx+1];

            // 界面导水率对左侧/右侧温度的导数
            dCdT_left  = dTKdK_left  * dconduct_dT[i];
            dCdT_right = dTKdK_right * dconduct_dT[i+1];

            double delt_psi = matric[nidx+1] - matric[nidx];

            // 上界面水量通量对本层水力状态变量的导数
            dWdQ_left[i] = (-dCdQ_left * delt_psi + conduct_int[i] + dCdQ_left) * dpsi_dpsi0[nidx];

            // 下界面水量通量对本层水力状态变量的导数
            dWdQ_right[i] = (-dCdQ_right * delt_psi - conduct_int[i] + dCdQ_right) * dpsi_dpsi0[nidx+1];

            // 上界面水量通量对本层温度状态变量的导数
            dWdE_left[i] = -dCdT_left * delt_psi + conduct_int[i] * dLiqpsi_dT[nidx] + dCdT_left;

            // 下界面水量通量对本层温度状态变量的导数
            dWdE_right[i] = -dCdT_right * delt_psi - conduct_int[i] * dLiqpsi_dT[nidx+1] + dCdT_right;
        }
    }

    // 底部边界条件
    if (options.NOFLUX) {
        nidx = cell->Nnode - 1;
        conduct_int[nidx] = 0.0;
        liquid_flux[nidx] = 0.0;
        dWdQ_left[nidx] = 0.0;
        dWdQ_right[nidx] = 0.0;
        dWdE_left[nidx] = 0.0;
        dWdE_right[nidx] = 0.0;
    }
}