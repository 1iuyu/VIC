/******************************************************************************
* @section DESCRIPTION
*
* This subroutine calculates the liquid water fluxes between snow/soil 
* layers and between adjacent layers, and computes the derivatives of 
* these fluxes with respect to the state variables.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @section PUBLICLY_FUNCTION.
*
* Calculate liquid water fluxes between snow/soil layers and adjacent layers,
* together with their derivatives.
******************************************************************************/
void
calc_liquid_fluxes(energy_bal_struct *energy,
                   cell_data_struct  *cell,
                   snow_data_struct  *snow,
                   soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    extern option_struct options;

    /* Initialize variables */
    size_t i, nidx;
    size_t Nsoil = cell->Nsoil;
    size_t Nsnow = snow->Nsnow;
    const double TuningFactor = 0.75;  // Tuning factor for scaling
    const double MuWater = 0.001792;   // Dynamic viscosity [Pa s]
    const double eps = 1.0e-12;
    double dzp, zdn, zdp;
    double relSatMP = 0.0;
    double dalpha_dice = 0.0;
    double dexpt_dice = 0.0;
    double dmpar_dice = 0.0;
    double dWsat_dice = 0.0;
    double dKsat_dice = 0.0;
    double dsatcut_dice = 0.0;
    double conduct_mp = 0.0;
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
    double *VG_airin = snow->VG_airin;
    double *VG_satcut = snow->VG_satcut;
    double *Ksat_snow = snow->Ksat_snow;
    double *Wsat_snow = snow->Wsat_snow;
    double *Wpwp_snow = snow->Wpwp_snow;
    double *theta_liq = snow->theta_liq;
    double *theta_ice = snow->theta_ice;
    double *matric = cell->matric;
    double *matric_snow = snow->matric_snow;
    double *VG_alpha = snow->VG_alpha;
    double *VG_mpar = snow->VG_mpar;
    double *VG_expt = snow->VG_expt;
    double *dhdT_snow = snow->dhdT_snow;
    double *dhdwat_snow =snow->dhdwat_snow;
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
    double *dpsi_dpsi0 = cell->dpsi_dpsi0;
    double *dLiqpsi_dT = cell->dLiqpsi_dT;
    double *dtheta_dpsi = cell->dtheta_dpsi;
    double *dconduct_dT = energy->dconduct_dT;
    double *dconduct_dpsi = cell->dconduct_dpsi;

    // 雪层液态水通量
    for (i = 0; i < Nsnow; i++) {

        // Yamaguchi et al. (2012): dry snow density [kg/m3]
        double tmp_radius = snow->radius[i] * 1.0e-6;
        double ice_mass = max(theta_ice[i] * CONST_RHOICE / (2.0 * tmp_radius), eps);
        VG_alpha[i] = 4.4e6 * pow(ice_mass, -0.98);

        // Yamaguchi et al. (2012): VG n parameter
        VG_expt[i] = 1.0 + 2.7e-3 * pow(ice_mass, 0.61);

        // VG m parameter
        VG_mpar[i] = 1.0 - 1.0 / VG_expt[i];

        // VG参数导数
        if (ice_mass > eps) {
            dalpha_dice = -0.98 * VG_alpha[i] / theta_ice[i];
            dexpt_dice = 0.61 * (VG_expt[i] - 1.0) / theta_ice[i];
        } else {
            dalpha_dice = 0.0;
            dexpt_dice = 0.0;
        }
        dmpar_dice = dexpt_dice / (VG_expt[i] * VG_expt[i]);

        // Saturated liquid water content [m3/m3]
        Wsat_snow[i] = (1.0 - theta_ice[i]) * CONST_RHOICE / CONST_RHOFW;
        dWsat_dice = -CONST_RHOICE / CONST_RHOFW;

        // theta_ice 对总水量和温度的导数
        double dThetaIce_dwat = (CONST_RHOFW / CONST_RHOICE) * (1.0 - dtheta_dwat[i]);
        double dThetaIce_dT = -(CONST_RHOFW / CONST_RHOICE) * dtheta_dT[i];

        // Dynamic residual water content [m3/m3]
        double wpwp_res = param.SNOW_LIQUID_RESID;
        double wpwp_liq = param.SNOW_MAX_LIQUID_FRAC * max(theta_liq[i], 0.0);
        double wpwp_limit = max(Wsat_snow[i] - param.TOL_B, 0.0);

        Wpwp_snow[i] = min(wpwp_res, min(wpwp_liq, wpwp_limit));

        double dWpwp_dice = 0.0;
        double dWpwp_dliq = 0.0;
        if (wpwp_limit <= wpwp_res + eps && wpwp_limit <= wpwp_liq + eps) {
            dWpwp_dice = (Wsat_snow[i] > param.TOL_B) ? dWsat_dice : 0.0;
            dWpwp_dliq = 0.0;
        }
        else if (wpwp_res <= wpwp_liq + eps && wpwp_res <= wpwp_limit + eps) {
            dWpwp_dice = 0.0;
            dWpwp_dliq = 0.0;
        }
        else if (theta_liq[i] > 0.0) {
            dWpwp_dice = 0.0;
            dWpwp_dliq = param.SNOW_MAX_LIQUID_FRAC;
        }

        double dWpwp_dwat = dWpwp_dice * dThetaIce_dwat + dWpwp_dliq * dtheta_dwat[i];
        double dWpwp_dT = dWpwp_dice * dThetaIce_dT + dWpwp_dliq * dtheta_dT[i];

        // Calonne et al. (2012): saturated hydraulic conductivity [m/s]
        if (1.0 - theta_ice[i] > 0.25) {
            Ksat_snow[i] = CONST_RHOFW * CONST_G / MuWater *
                        TuningFactor * pow(2.0 * tmp_radius, 2.0) *
                        exp(-0.013 * theta_ice[i] * CONST_RHOICE);
            dKsat_dice = -0.013 * CONST_RHOICE * Ksat_snow[i];
        }
        else {
            // Eq. 5 in Golden, K. M., H. Eicken, A. L. Heaton, J. Miner, D. J. Pringle, and J. Zhu (2007), 
            // Thermal evolution of permeability and microstructure in sea ice, Geophys. Res. Lett., 34, L16501, 
            // doi:10.1029/2007GL030447:
            double one_minus = 1.0 - min(1.0, theta_ice[i]);
            Ksat_snow[i] = 3e-8 * pow(one_minus, 3.0) * (CONST_G * CONST_RHOFW) / MuWater;
            if (theta_ice[i] < 1.0) {
                dKsat_dice = -3.0 * Ksat_snow[i] / one_minus;
            } else {
                dKsat_dice = 0.0;
            }
        }

        // Set air entry pressure
        VG_airin[i] = AirEntryPressureHead(0.005, 273.0);

        // Calculate saturation at cut-off point h_e (see Ippisch et al (2006)).
        double abs_ah = max(fabs(VG_alpha[i] * VG_airin[i]), 1.0e-30);
        double pow_ah_n = pow(abs_ah, VG_expt[i]);
        double base = 1.0 + pow_ah_n;
        VG_satcut[i] = pow(base, -VG_mpar[i]);

        double dln_alpha = (VG_alpha[i] > 0.0) ? dalpha_dice / VG_alpha[i] : 0.0;
        double dln_pow_ah_n = VG_expt[i] * dln_alpha
                            + log(abs_ah) * dexpt_dice;
        double dln_base = (pow_ah_n / base) * dln_pow_ah_n;

        dsatcut_dice = VG_satcut[i] * 
                    (-VG_mpar[i] * dln_base - log(base) * dmpar_dice);

        // 各参数对总水量和温度的链式导数
        double dalpha_dwat = dalpha_dice * dThetaIce_dwat;
        double dalpha_dT = dalpha_dice * dThetaIce_dT;
        double dexpt_dwat = dexpt_dice * dThetaIce_dwat;
        double dexpt_dT = dexpt_dice * dThetaIce_dT;
        double dmpar_dwat = dmpar_dice * dThetaIce_dwat;
        double dmpar_dT = dmpar_dice * dThetaIce_dT;

        double dWsat_dwat = dWsat_dice * dThetaIce_dwat;
        double dWsat_dT = dWsat_dice * dThetaIce_dT;

        double dKsat_dwat = dKsat_dice * dThetaIce_dwat;
        double dKsat_dT = dKsat_dice * dThetaIce_dT;

        double dsatcut_dwat = dsatcut_dice * dThetaIce_dwat;
        double dsatcut_dT = dsatcut_dice * dThetaIce_dT;

        double theta_range = Wsat_snow[i] - Wpwp_snow[i];
        double dtheta_range_dwat = dWsat_dwat - dWpwp_dwat;
        double dtheta_range_dT = dWsat_dT - dWpwp_dT;

        // Dry snow: no matrix liquid water transport
        if (theta_range <= 1.0e-10) {
            matric_snow[i] = -1.0e6;
            conductivity[i] = 0.0;
            dconduct_dT[i] = 0.0;
            dconduct_dwat[i] = 0.0;
            dhdT_snow[i] = 0.0;
            dhdwat_snow[i] = 0.0;
            continue;
        }

        relSatMP = (theta_liq[i] - Wpwp_snow[i]) / theta_range;

        if (relSatMP <= 1.0e-10) {
            matric_snow[i]   = -1.0e6;
            conductivity[i]  = 0.0;
            dconduct_dT[i]   = 0.0;
            dconduct_dwat[i] = 0.0;
            dhdT_snow[i]     = 0.0;
            dhdwat_snow[i]   = 0.0;
            continue;
        }

        // Saturated snow: pressure head is limited by air entry pressure
        double Se_satcut = min(1.0, max(VG_satcut[i], 1.0e-10)); 
        if (relSatMP >= Se_satcut - 1.0e-10) {
            matric_snow[i] = -VG_airin[i];
            conductivity[i] = Ksat_snow[i];
            dconduct_dT[i] = dKsat_dT;
            dconduct_dwat[i] = dKsat_dwat;
            dhdT_snow[i] = 0.0;
            dhdwat_snow[i] = 0.0;
            continue;
        }

        // Se 对 theta_m 和 T 的导数
        double dnum_dwat = dtheta_dwat[i] - dWpwp_dwat;
        double dnum_dT = dtheta_dT[i]   - dWpwp_dT;
        double dSe_dwat = (dnum_dwat * theta_range -
                          (theta_liq[i] - Wpwp_snow[i]) * dtheta_range_dwat) /
                          (theta_range * theta_range);
        double dSe_dT = (dnum_dT * theta_range -
                        (theta_liq[i] - Wpwp_snow[i]) * dtheta_range_dT) /
                        (theta_range * theta_range);

        // Inverse van Genuchten equation with Ippisch correction
        double ratio = Se_satcut / relSatMP;
        double A = pow(ratio, 1.0 / VG_mpar[i]);
        double C = A - 1.0;
        double powC_invn = pow(C, 1.0 / VG_expt[i]);
        matric_snow[i] = -VG_airin[i] - powC_invn / VG_alpha[i];

        // 偏导：h = h(Se, alpha, n, m, satcut)
        // 先算显式偏导
        double dh_dSe = A / (VG_alpha[i] * VG_mpar[i] * VG_expt[i] * relSatMP) *
                        pow(C, 1.0 / VG_expt[i] - 1.0);

        // 对 alpha 的偏导（固定 Se, n, m, satcut）
        double dh_dalpha_explicit = powC_invn / (VG_alpha[i] * VG_alpha[i]);

        // 对 n 的偏导（固定 alpha, m, satcut, Se）
        double dh_dn_explicit = -(1.0 / VG_alpha[i]) * powC_invn *
                                (-log(C) / (VG_expt[i] * VG_expt[i]));

        // 对 m 的偏导（固定 alpha, n, satcut, Se）
        double dC_dm = -log(ratio) / (VG_mpar[i] * VG_mpar[i]) * A;
        double dh_dm_explicit = -(1.0 / VG_alpha[i]) *
                                (1.0 / VG_expt[i]) * pow(C, 1.0 / VG_expt[i] - 1.0) * dC_dm;

        // 对 satcut 的偏导（固定 alpha, n, m, Se）
        double dC_dsatcut = (1.0 / VG_mpar[i]) * pow(ratio, 1.0 / VG_mpar[i] - 1.0) / relSatMP;
        double dh_dsatcut_explicit = -(1.0 / VG_alpha[i]) *
                                    (1.0 / VG_expt[i]) * pow(C, 1.0 / VG_expt[i] - 1.0) *
                                    dC_dsatcut;
        // 总导数
        dhdwat_snow[i] = dh_dSe * dSe_dwat +
                       dh_dalpha_explicit * dalpha_dwat +
                       dh_dn_explicit * dexpt_dwat +
                       dh_dm_explicit * dmpar_dwat +
                       dh_dsatcut_explicit * dsatcut_dwat;

        dhdT_snow[i] = dh_dSe * dSe_dT +
                       dh_dalpha_explicit * dalpha_dT +
                       dh_dn_explicit * dexpt_dT +
                       dh_dm_explicit * dmpar_dT +
                       dh_dsatcut_explicit * dsatcut_dT;

        // Mualem 相对导水率
        double u = pow(relSatMP, 1.0 / VG_mpar[i]);
        double one_minus_u = max(0.0, 1.0 - u);

        double inner = 1.0 - pow(one_minus_u, VG_mpar[i]);
        double rel_conduct = sqrt(relSatMP) * inner * inner;

        // dkr/dSe（固定 m）
        double dkr_dSe_explicit = 0.5 * inner * inner / sqrt(relSatMP) +
                2.0 * sqrt(relSatMP) * inner *
                pow(one_minus_u, VG_mpar[i] - 1.0) *
                pow(relSatMP, 1.0 / VG_mpar[i] - 1.0);

        // dkr/dm（固定 Se）
        double du_dm = u * (-log(relSatMP) / (VG_mpar[i] * VG_mpar[i]));
        double d_one_minus_u_dm = -du_dm;
        double pow_omu_m = pow(one_minus_u, VG_mpar[i]);
        double dinner_dm = -pow_omu_m *
            (log(max(one_minus_u, 1.0e-30)) +
             VG_mpar[i] * d_one_minus_u_dm / max(one_minus_u, 1.0e-30));

        double dkr_dm_explicit = 2.0 * sqrt(relSatMP) * inner * dinner_dm;

        // 总导数
        conductivity[i] = Ksat_snow[i] * rel_conduct;

        dconduct_dwat[i] = dKsat_dwat * rel_conduct +
                           Ksat_snow[i] * (dkr_dSe_explicit * dSe_dwat +
                           dkr_dm_explicit * dmpar_dwat);

        dconduct_dT[i] = dKsat_dT * rel_conduct +
                         Ksat_snow[i] * (dkr_dSe_explicit * dSe_dT +
                         dkr_dm_explicit * dmpar_dT);
    }

    // 计算冻土导致的不透水率
    for (i = 0; i < Nsoil; i++) {
        nidx = Nsnow + i;
        double ice_equiv = ice[i] * (CONST_RHOICE / CONST_RHOFW);
        double denom = liq[i] + ice_equiv - Wpwp_node[i];
        if (denom > 1.0e-10) {  // 防止除零
            frac_ice[i] = min(1.0, ice_equiv / denom);

            // derivative of ice impedance factor with respect to temperature
            dimped_dT = log(10.0) * (-param.SOIL_ICEIMPEDE) * soil_imped[i] * dtheta_dT[nidx] / denom;
            dimped_dliq = log(10.0) * (-param.SOIL_ICEIMPEDE) * soil_imped[i] / denom;
        }
        else {
            frac_ice[i] = 0.0;  // 极端干燥情况（无可流动水）
            dimped_dT = 0.0;
            dimped_dliq = 0.0;
        }
        soil_imped[i] = pow(10.0, frac_ice[i] * param.SOIL_ICEIMPEDE);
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
                dWdQ_left[i] = dCdQ_left * head_diff + conduct_int[i] * dhdwat_snow[i];
                dWdQ_right[i] = dCdQ_right * head_diff - conduct_int[i] * dhdwat_snow[i+1];
            }
            else if (i == Nsnow - 1) {
                dCdQ_left = dTKdK_left * dconduct_dwat[i];
                dCdQ_right = dTKdK_right * dconduct_dpsi[0];

                // Flux derivatives with respect to temperature
                dWdE_left[i] = dCdT_left * head_diff + conduct_int[i] * dhdT_snow[i];
                dWdE_right[i] = dCdT_right * head_diff - conduct_int[i] * dLiqpsi_dT[0];

                // Flux derivatives with respect to total water content
                dWdQ_left[i] = dCdQ_left * head_diff + conduct_int[i] * dhdwat_snow[i];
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