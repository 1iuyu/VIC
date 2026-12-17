/******************************************************************************
 * @section DESCRIPTION
 *
 * This subroutine calculate the vapor fluxes between soil nodes due to changes
 * in potential gradient and temperature gradient. (The fluxes resulting from 
 * the temperature gradient will be multiplied by an enhancement factor.)
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    Calculate the vapor fluxes between soil nodes.
 *****************************************************************************/
int
calc_vapor_flux(double             pressure,
                energy_bal_struct *energy,
                cell_data_struct  *cell,
                snow_data_struct  *snow,
                soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    extern option_struct     options;
    /* Initialize variables */
    size_t i, nidx;
    double air = 0.0;
    double dzp, zdn, zdp;
    const double coef_vapor = 0.6;
    const double vapor_exp  = 1.0;
    double enhance = 0.0;
    double dair_dT, dair_dpsi;
    double qsdT = 0.0;
    double qsaT = 0.0;
    double esaT = 0.0;
    double esdT = 0.0;
    double air_density = 0.0;
    double enhanc_fact = 0.0;
    double zc_node[MAX_SNOWS+1] = {0};
    double Zsum_node[MAX_SNOWS+1] = {0};
    double rel_humid[MAX_NODES] = {0};
    double Dv_vapor[MAX_NODES] = {0};
    double Dv_therm[MAX_NODES] = {0};
    double drho_dT[MAX_NODES] = {0};
    double vapor_rho[MAX_NODES] = {0};
    double drho_dpsi[MAX_NODES] = {0};
    double dRH_dT[MAX_NODES] = {0};
    double dRH_dpsi[MAX_NODES] = {0};
    double dDveff_dT[MAX_NODES] = {0};
    double dDveff_dpsi[MAX_NODES] = {0};
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *pack_T = snow->pack_T;
    double *soil_T = cell->soil_T;
    double *zc_snow = snow->zc_snow;
    double *Zsum_snow = snow->Zsum_snow;
    double *soil_pore = soil_con->soil_pore;
    double *zc_soil = soil_con->zc_soil;
    double *Zsum_soil = soil_con->Zsum_soil;
    double *dpsi_dT = cell->dpsi_dT;
    double *matric = cell->matric;
    double *dwat_dpsi0 = cell->dwat_dpsi0;
    double *dtheta_dT = energy->dtheta_dT;
    double *dtheta_dpsi = cell->dtheta_dpsi;
    double *dWdQ_left = energy->dWdQ_left;
    double *dWdQ_right = energy->dWdQ_right;
    double *dWdE_left = energy->dWdE_left;
    double *dWdE_right = energy->dWdE_right;
    double *vapor_flux = cell->vapor_flux;
    double *clay_node = soil_con->clay_node;
    double *dpsi_dpsi0 = cell->dpsi_dpsi0;

    // 初始化变量
    size_t Nsnow = snow->Nsnow;
    size_t tmp_Nsnow = Nsnow;
    double h2osfc = cell->h2osfc;
    for (i = 0; i < tmp_Nsnow; i++) {
        zc_node[i] = zc_snow[i];
        Zsum_node[i] = Zsum_snow[i];
    }
    if (cell->h2osfc > param.TOL_A) {
        zc_node[Nsnow] = 0.5 * cell->h2osfc + Zsum_snow[Nsnow-1];
        Zsum_node[Nsnow] = cell->h2osfc + Zsum_snow[Nsnow-1];
    }
    else {
        zc_node[Nsnow] = zc_soil[0] + Zsum_snow[Nsnow-1];
        Zsum_node[Nsnow] = Zsum_soil[0] + Zsum_snow[Nsnow-1];
    }

    // 雪层水汽扩散
    if (Nsnow > 0) {
        for (i = 0; i < Nsnow; i++) {
            Dv_vapor[i] = 0.00009 * (CONST_PSTD / pressure) *
                                pow(pack_T[i] / CONST_TKFRZ, 14.0);
            Dv_therm[i] = 0.0;
            // 计算冰面饱和比湿
            svp_flags(pack_T[i], pressure, 
                      NULL, &qsaT, 
                      NULL, &qsdT, QSAT | QSDT);
            air_density = pressure / (CONST_RDAIR * pack_T[i]);
            dair_dT = -air_density / pack_T[i];
            vapor_rho[i] = qsaT * air_density;
            drho_dT[i] = qsdT * air_density + qsaT * dair_dT;
            drho_dpsi[i] = 0.0;
            rel_humid[i] = 1.0;
            dRH_dT[i] = 0.0;
            dRH_dpsi[i] = 0.0;
            dDveff_dT[i] = 14.0 * Dv_vapor[i] / pack_T[i];
            dDveff_dpsi[i] = 0.0;
        }
    }

    // 表层水汽扩散
    if (h2osfc > param.TOL_A) {
        double h2osfc_T = cell->h2osfc_T;
        svp_flags(h2osfc_T, pressure, 
                  NULL, &qsaT, 
                  NULL, &qsdT, QSAT | QSDT);
        air_density = pressure / (CONST_RDAIR * h2osfc_T);
        if (cell->IS_GLAC) {
            vapor_rho[Nsnow] = qsaT * air_density;
            dair_dT = -air_density / h2osfc_T;
            drho_dT[Nsnow] = qsdT * air_density + qsaT * dair_dT; 
            Dv_vapor[Nsnow] = 0.00009 * (CONST_PSTD / pressure) *
                                pow(h2osfc_T / CONST_TKFRZ, 14.0);
        }
        else if (cell->IS_WET) {
            vapor_rho[Nsnow] = qsaT * air_density;
            drho_dT[Nsnow] = qsdT * air_density + qsaT * dair_dT;
            Dv_vapor[Nsnow] = CONST_VAPDIFF * pow(h2osfc_T / CONST_TKFRZ, 2.0) *
                                (CONST_PSTD / pressure); // 水层：使用自由水面扩散系数
        }
        tmp_Nsnow++;
    }

    // 土层水汽扩散
    size_t Nsoil = cell->Nsoil;
    for (i = 0; i < Nsoil; i++) {
        nidx = i + tmp_Nsnow;
        air = soil_pore[i] - ice[i] - liq[i];
        if (air > 0.0 && matric[i] < 0.0) {
            // Calculate vapor fluxes due to temperature gradient
            double Dv0 = CONST_VAPDIFF * pow(soil_T[i] / CONST_TKFRZ, 2.0) *
                        (CONST_PSTD / pressure);
            Dv0 *= coef_vapor * pow(air, vapor_exp);
            dair_dT = (CONST_RHORATIO - 1.0) * dtheta_dT[nidx];
            dair_dpsi = (CONST_RHORATIO - 1.0) * dtheta_dpsi[i] - CONST_RHORATIO * dwat_dpsi0[i];
            double dDv0_dT = Dv0 * (2.0 / soil_T[i] + vapor_exp / air * dair_dT);
            double dDv0_dpsi = Dv0 * (vapor_exp / air * dair_dpsi);

            // 饱和水汽密度及导数
            svp_flags(soil_T[i], pressure,
                      &esaT, &qsaT, 
                      &esdT, &qsdT, 
                      ESAT | QSAT | ESDT |QSDT);

            // Calculate relative humidity
            rel_humid[nidx] = exp(CONST_MWWV * CONST_G / CONST_RGAS / soil_T[i] * matric[i]);
            dRH_dpsi[nidx] = rel_humid[nidx] * CONST_MWWV * CONST_G / (CONST_RGAS * soil_T[i]) *
                          dpsi_dpsi0[i];
            dRH_dT[nidx] = rel_humid[nidx] * CONST_MWWV * CONST_G / CONST_RGAS *
                        (dpsi_dT[i] / soil_T[i] - matric[i] / (soil_T[i] * soil_T[i]));

            // 计算土层空气密度
            air_density = (pressure - 0.378 * esaT) / (CONST_RDAIR * soil_T[i]);
            double dair_dens_dT = -0.378 * esaT / (CONST_RDAIR * soil_T[i]) -
                                      air_density / soil_T[i];
            // 饱和水汽密度（kg/m3）
            double sat_vap_dens = qsaT * air_density;
            
            // 饱和水汽密度的温度导数（kg/m3/K）
            double sat_vap_dens_dT = qsdT * air_density + qsaT * dair_dens_dT;

            // 实际水汽密度
            vapor_rho[nidx] = rel_humid[nidx] * sat_vap_dens;
            drho_dT[nidx] = dRH_dT[nidx] * sat_vap_dens + rel_humid[nidx] * sat_vap_dens_dT;
            drho_dpsi[nidx] = dRH_dpsi[nidx] * sat_vap_dens;

            // Calculate vapor fluxes due to potential gradient
            if (clay_node[i] <= 0.02) {
                enhanc_fact = soil_pore[i] * (1.0 + 2.6 / sqrt(0.02));
            } else {
                enhanc_fact = soil_pore[i] * (1.0 + 2.6 / sqrt(clay_node[i]));
            }
            // 计算指数项
            double expon_arg = -pow(enhanc_fact * liq[i] / soil_pore[i], 4.0);
            double expon = 0.0;
            double denhance_dliq = 3.0 / soil_pore[i];
            if (expon_arg > -50.0) {
                expon = exp(expon_arg);
                denhance_dliq += 34.0 * pow(enhanc_fact / soil_pore[i], 4.0) *
                                 pow(liq[i], 3.0) * expon;
            }
            enhance = 9.5 + 3.0 * liq[i] / soil_pore[i] - 8.5 * expon;
            // 增强因子对温度和总基质势的导数
            double denhance_dT = denhance_dliq * dtheta_dT[nidx];
            double denhance_dpsi = denhance_dliq * dtheta_dpsi[i];
            // 温度梯度驱动 + 湿度梯度驱动
            Dv_therm[nidx] = Dv0 * enhance * rel_humid[nidx] * sat_vap_dens_dT;
            Dv_vapor[nidx] = Dv0 * enhance * sat_vap_dens;
            dDveff_dT[nidx] = dDv0_dT * enhance * sat_vap_dens + Dv0 * denhance_dT * 
                              sat_vap_dens + Dv0 * enhance * sat_vap_dens_dT;
            dDveff_dpsi[nidx] = dDv0_dpsi * enhance * sat_vap_dens + 
                                Dv0 * denhance_dpsi * sat_vap_dens;
        }
        else {
            rel_humid[nidx] = 1.0;
            dRH_dT[nidx] = 0.0;
            dRH_dpsi[nidx] = 0.0;
            drho_dT[nidx] = 0.0;
            vapor_rho[nidx] = 0.0;
            drho_dpsi[nidx] = 0.0;
            Dv_vapor[nidx] = 0.0;
            Dv_therm[nidx] = 0.0;
            dDveff_dT[nidx] = 0.0;
            dDveff_dpsi[nidx] = 0.0;
        }
    }
    
    // 计算层间调和平均传导系数
    size_t Nnode = cell->Nnode;
    for (i = 0; i < Nnode; i++) {
        if (i < Nsnow) {
            dzp = zc_node[i+1] - zc_node[i];
            zdn = Zsum_node[i] - zc_node[i];
            zdp = zc_node[i+1] - Zsum_node[i];     
        }
        else {
            nidx = i - Nsnow;
            dzp = zc_soil[nidx+1] - zc_soil[nidx];
            zdn = Zsum_soil[nidx] - zc_soil[nidx];
            zdp = zc_soil[nidx+1] - Zsum_soil[nidx];
        }
        // Derivatives of harmonic mean coefficients
        double conv_vapor = 0.0;
        double dconv_dDv_left = 0.0;
        double dconv_dDv_right = 0.0;
        double denom_vapor = Dv_vapor[i] * zdp + Dv_vapor[i+1] * zdn;
        if (denom_vapor > 0.0) {
            conv_vapor = Dv_vapor[i] * Dv_vapor[i+1] * dzp / denom_vapor;
            dconv_dDv_left = Dv_vapor[i+1] * Dv_vapor[i+1] * dzp *
                                zdn / (denom_vapor * denom_vapor);
            dconv_dDv_right = Dv_vapor[i] * Dv_vapor[i] * dzp *
                                zdp / (denom_vapor * denom_vapor);
        }
        
        // Derivatives of harmonic mean coefficients with respect to temperature
        double dconv_dT_left = dconv_dDv_left * dDveff_dT[i]; 
        double dconv_dT_right = dconv_dDv_right * dDveff_dT[i+1];
        // Derivatives of conv_vapor with respect to total matric potential
        double dconv_dpsi_left = dconv_dDv_left * dDveff_dpsi[i];
        double dconv_dpsi_right = dconv_dDv_right * dDveff_dpsi[i+1];
        if (i < Nsnow) {
            // Vapor density difference
            double delt_rho = vapor_rho[i] - vapor_rho[i+1];
            // Vapor flux
            vapor_flux[i] = conv_vapor * delt_rho;
            // Derivatives with respect to temperature
            dWdE_left[i] += dconv_dT_left * delt_rho + conv_vapor * drho_dT[i];
            dWdE_right[i] += dconv_dT_right * delt_rho - conv_vapor * drho_dT[i+1];

            if (i < Nsnow - 1) {
                // Derivatives with respect to total water content
                dWdQ_left[i] += 0.0;
                dWdQ_right[i] += 0.0;
            }
            else if (i == Nsnow - 1) {
                dWdQ_left[i] += 0.0;
                dWdQ_right[i] += dconv_dpsi_right * delt_rho - conv_vapor * drho_dpsi[i+1];
            }
        }
        else {
            double denom_therm = Dv_therm[i] * zdp + Dv_therm[i+1] * zdn;
            double conv_temp = 0.0;
            if (denom_therm > 0.0) {
                conv_temp = Dv_therm[i] * Dv_therm[i+1] * dzp / denom_therm;
            }

            // 湿度差与温度差
            double delt_RH = rel_humid[i] - rel_humid[i+1];
            double delt_T = soil_T[nidx] - soil_T[nidx+1];

            // 水汽通量 = 热梯度项 + 湿度梯度项
            vapor_flux[i] = conv_temp * delt_T + conv_vapor * delt_RH;
            // 将水汽通量导数加入界面总水通量导数
            dWdQ_left[i] += dconv_dpsi_left * delt_RH + conv_vapor * dRH_dpsi[i];
            dWdQ_right[i] += dconv_dpsi_right * delt_RH - conv_vapor * dRH_dpsi[i+1];

            // 将水汽通量温度导数加入界面总水通量导数
            dWdE_left[i] += conv_temp + dconv_dT_left * delt_RH + conv_vapor * dRH_dT[i];
            dWdE_right[i] += -conv_temp + dconv_dT_right * delt_RH - conv_vapor * dRH_dT[i+1];
        }
    }
    
    // 底部边界条件
    if (options.NOFLUX) {
        nidx = cell->Nnode - 1;
        vapor_flux[nidx] = 0.0;
        dWdQ_left[nidx] = 0.0;
        dWdQ_right[nidx] = 0.0;
        dWdE_left[nidx] = 0.0;
        dWdE_right[nidx] = 0.0;
    }

    return (0);
}