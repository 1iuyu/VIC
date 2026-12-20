/******************************************************************************
 * @section DESCRIPTION
 *
 * This subroutine calculate the hydraulic conductivity of the soil layer.
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    Calculate the hydraulic conductivity of the soil layer.
 *****************************************************************************/
void
soil_hydraulic_conductivity(energy_bal_struct *energy,
                            cell_data_struct  *cell,
                            snow_data_struct  *snow,
                            soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    extern option_struct     options;
    /* Initialize variables */
    size_t i, nidx;
    size_t Nsoil = cell->Nsoil;
    size_t Nsnow = snow->Nsnow;
    const double ice_param = -6.0;
    double dzp, zdn, zdp;
    double relSatMP = 0.0;
    double conduct_mp;
    double k_int = 0.0;
    double dTKdK_left = 0.0;
    double dTKdK_right = 0.0;
    double dimped_dT, dimped_dliq;
    double dTK_dpsi_noice;
    double dmacro_dliq, dmacro_dpsi, dmacro_dT;
    double dmicro_dT, dmicro_dpsi;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double frac_ice[MAX_SOILS] = {0};
    double dhdT_snow[MAX_SNOWS] = {0};
    double dhdQ_snow[MAX_SNOWS] = {0};
    double *pack_T = snow->pack_T;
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
    double *conductivity = cell->conductivity;
    double *conduct_int = cell->conduct_int;
    double *liquid_flux = cell->liquid_flux;
    double *soil_imped = cell->soil_imped;
    double *dtheta_dT = energy->dtheta_dT;
    double *dtheta_dpsi = cell->dtheta_dpsi;
    double *dconduct_dT = cell->dconduct_dT;
    double *dconduct_dpsi = cell->dconduct_dpsi;
    double *dpsi_dpsi0 = cell->dpsi_dpsi0;
    double *dLiqpsi_dT = cell->dLiqpsi_dT;

    // 雪层液态水通量
    double dSe_dT = 0.0;
    double dSe_dwat = 0.0;
    for (i = 0; i < Nsnow; i++) {
        double theta_range = Wsat_snow[i] - Wpwp_snow[i];
        double frac_liq = SnowFreezingCurve(SNOWLIQ_FLAG, pack_T[i], 0.0);
        // Derivatives of saturated water content
        double dThetaSat_dT = dtheta_dT[nidx] * (CONST_RHOFW / CONST_RHOICE);
        double dThetaSat_dwat = -(1.0 - frac_liq) * (CONST_RHOFW / CONST_RHOICE);
        if (theta_range > 1.0e-10) {
            relSatMP = (theta_liq[i] - Wpwp_snow[i]) / theta_range;
            relSatMP = min(1.0, max(0.0, relSatMP));
            // Effective saturation derivatives
            dSe_dT = (dtheta_dT[i] - relSatMP * dThetaSat_dT) / theta_range;
            dSe_dwat = (dtheta_dwat[i] - relSatMP * dThetaSat_dwat) / theta_range;     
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
        // Saturated snow: pressure head is limited by air entry pressure
        if (relSatMP >= 1.0 - 1.0e-10) {
            matric_snow[i] = -VG_airin[i];
            conductivity[i] = Ksat_snow[i];
            dconduct_dT[i] = 0.0;
            dconduct_dwat[i] = 0.0;
            dhdT_snow[i] = 0.0;
            dhdQ_snow[i] = 0.0;
            continue;
        }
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
        double relconduct = sqrt(relSatMP) * inner * inner;

        // Derivative of relative hydraulic conductivity
        double dkr_dSe = 0.5 * inner * inner / sqrt(relSatMP) +
                         2.0 * sqrt(relSatMP) * inner *
                         pow(1.0 - pow(relSatMP, 1.0 / VG_mpar[i]), VG_mpar[i] - 1.0) *
                         pow(relSatMP, 1.0 / VG_mpar[i] - 1.0);

        conductivity[i] = Ksat_snow[i] * relconduct;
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

    // Calculates liquid moisture flux between snow nodes
    for (i = 0; i < Nsnow - 1; i++) {
        double dzp = zc_snow[i+1] - zc_snow[i];
        double zdn = Zsum_snow[i] - zc_snow[i];
        double zdp = zc_snow[i+1] - Zsum_snow[i];
        double denom = conductivity[i] * zdp + conductivity[i+1] * zdn;
        if (denom > 1.0e-30) {
            conduct_int[i] = conductivity[i] * conductivity[i+1] / denom;
            dTKdK_left = conductivity[i+1] * conductivity[i+1] * zdn / (denom * denom);
            dTKdK_right = conductivity[i] * conductivity[i] * zdp / (denom * denom);
        }

        double head_diff = matric_snow[i] - matric_snow[i+1] + dzp;

        // Interface liquid water flux
        liquid_flux[i] = conduct_int[i] * head_diff;

        // Derivatives of interface conductivity
        double dCdT_left = dTKdK_left * dconduct_dT[i];
        double dCdT_right = dTKdK_right * dconduct_dT[i+1];

        double dCdQ_left = dTKdK_left * dconduct_dwat[i];
        double dCdQ_right = dTKdK_right * dconduct_dwat[i+1];

        // Flux derivatives with respect to temperature
        dWdE_left[i] = dCdT_left * head_diff + conduct_int[i] * dhdT_snow[i];
        dWdE_right[i] = dCdT_right * head_diff - conduct_int[i] * dhdT_snow[i+1];

        // Flux derivatives with respect to total water content
        dWdQ_left[i] = dCdQ_left * head_diff + conduct_int[i] * dhdQ_snow[i];
        dWdQ_right[i] = dCdQ_right * head_diff - conduct_int[i] * dhdQ_snow[i+1];
    }

    // Calculates the liquid moisture flux between soil nodes.
    for (i = 0; i < Nsoil - 1; i++) {
        nidx = Nsnow + i;
        // 设置临时变量
        dzp = zc_soil[i+1] - zc_soil[i];
        zdn = Zsum_soil[i] - zc_soil[i];          /* 界面上节点距离 */
        zdp = zc_soil[i+1] - Zsum_soil[i];        /* 界面到下节点距离 */
        double denom = conductivity[nidx] * zdp + conductivity[nidx+1] * zdn;
        if (denom > 0.0) {
            conduct_int[nidx] = conductivity[nidx] * conductivity[nidx+1] / denom; // 调和平均
            // 中间因子 dK_int/dK_L, dK_int/dK_R （调和平均）
            dTKdK_left  = conductivity[nidx+1] * conductivity[nidx+1] * zdn / (denom * denom);
            dTKdK_right = conductivity[nidx] * conductivity[nidx] * zdp / (denom * denom);
        }

        // 界面导水率对左侧/右侧基质吸力的导数
        double dTKdpsi_left  = dTKdK_left  * dconduct_dpsi[i];
        double dTKdpsi_right = dTKdK_right * dconduct_dpsi[i+1];

        // 界面导水率对左侧/右侧温度的导数
        double dTKdT_left  = dTKdK_left  * dconduct_dT[nidx];
        double dTKdT_right = dTKdK_right * dconduct_dT[nidx+1];

        // 界面水通量
        liquid_flux[nidx] = conduct_int[nidx] * (matric[i] - matric[i+1] + dzp);

        double delt_psi = matric[i+1] - matric[i];

        // 上界面水量通量对本层水力状态变量的导数
        dWdQ_left[nidx] = (-dTKdpsi_left * delt_psi / dzp + conduct_int[nidx] + dTKdpsi_left) * dpsi_dpsi0[i];

        // 下界面水量通量对本层水力状态变量的导数
        dWdQ_right[nidx] = (-dTKdpsi_right * delt_psi / dzp - conduct_int[nidx] + dTKdpsi_right) * dpsi_dpsi0[i+1];

        // 上界面水量通量对本层温度状态变量的导数
        dWdE_left[nidx] = -dTKdT_left * delt_psi / dzp + conduct_int[nidx] * dLiqpsi_dT[i] + dTKdT_left;

        // 下界面水量通量对本层温度状态变量的导数
        dWdE_right[nidx] = -dTKdT_right * delt_psi / dzp - conduct_int[nidx] * dLiqpsi_dT[i+1] + dTKdT_right;
    }

    // 底部边界条件
    if (options.NOFLUX) {
        nidx = cell->Nnode - 1;
        conduct_int[Nsoil-1] = 0.0;
        liquid_flux[nidx] = 0.0;
        dWdQ_left[nidx] = 0.0;
        dWdQ_right[nidx] = 0.0;
        dWdE_left[nidx] = 0.0;
        dWdE_right[nidx] = 0.0;
    }
}