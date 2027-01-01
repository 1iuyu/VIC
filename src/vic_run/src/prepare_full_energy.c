/******************************************************************************
* @section DESCRIPTION
*
* This subroutine calculates the thermal properties (heat capacity, thermal
* conductivity, temperature component of enthalpy) together with their 
* derivatives.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @section PRIVATE_FUNCTION.
*
* Internal helper Constants.
******************************************************************************/
const double RHO_RATIO = CONST_RHOFW / CONST_RHOICE;
const double RHO_DAIR_CPDAIR = CONST_RHODAIR * CONST_CPDAIR;
const double RHO_FW_CPICE = CONST_RHOFW * CONST_CPICE;
const double RHO_FW_CPFWICE = CONST_RHOFW * CONST_CPFWICE;
const double RHO_ICE_CPICE = CONST_RHOICE * CONST_CPICE;

const double coef_snowA = RHO_FW_CPICE - RHO_DAIR_CPDAIR * RHO_RATIO;
const double coef_snowB = RHO_FW_CPFWICE - RHO_DAIR_CPDAIR;
const double coef_snowC = CONST_RHOFW * (-CONST_CPICE + CONST_CPFWICE) +
                      CONST_RHODAIR * (RHO_RATIO - 1.0) * CONST_CPDAIR;
const double coef_cold = RHO_ICE_CPICE - RHO_DAIR_CPDAIR;
const double coef_warm = RHO_FW_CPFWICE - RHO_DAIR_CPDAIR;
const double coef_latent = RHO_FW_CPFWICE - RHO_ICE_CPICE;


/******************************************************************************
* @section PUBLICLY_FUNCTION.
*
* Calculate thermal properties and derivatives for snow and soil layers.
******************************************************************************/
void
prepare_full_energy(double             pressure,
                    cell_data_struct  *cell,
                    energy_bal_struct *energy,
                    snow_data_struct  *snow,
                    soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    extern option_struct     options;
    size_t i, nidx;
    // 初始化
    size_t Nsnow = snow->Nsnow;
    size_t Nnode = cell->Nnode;
    size_t Nsoil = cell->Nsoil;
    double dzp, zdn, zdp, denom;
    double dThetaLiq_dwat, dThetaIce_dwat;
    double dThetaIce_dT;
    double qsaT = 0.0, qsdT = 0.0;
    double h2osfc = cell->h2osfc;
    double coverage = snow->coverage;
    // 指针赋值
    double *T = energy->T;
    double *liq = cell->liq;
    double *ice = cell->ice;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *theta_moist = snow->theta_moist;
    double *Cs_soil = soil_con->Cs_soil;
    double *Cs_node = energy->Cs_node;
    double *Cm_node = energy->Cm_node;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;
    double *snow_density = snow->density;
    double *Wsat_node = soil_con->Wsat_node;
    double *TK_VLMT = soil_con->TK_VLMT;
    double *TK_Wairdry = soil_con->TK_Wairdry;
    double *wet_soilnum = soil_con->wet_soilnum;
    double *wet_soilden = soil_con->wet_soilnum;
    double *dry_soilnum = soil_con->dry_soilnum;
    double *dry_soilden = soil_con->dry_soilden;
    double *pack_T = snow->pack_T;
    double *zc_snow = snow->zc_snow;
    double *dz_snow = snow->dz_snow;
    double *soil_T = cell->soil_T;
    double *matric = cell->matric;
    double *compress = cell->compress;
    double *dCs_dT = energy->dCs_dT;
    double *dCm_dT = energy->dCm_dT;
    double *dtheta_dT = energy->dtheta_dT;
    double *dEdW_left = energy->dEdW_left;
    double *dEdW_right = energy->dEdW_right;
    double *dEdT_left = energy->dEdT_left;
    double *dEdT_right = energy->dEdT_right;
    double *dCs_dpsi0 = cell->dCs_dpsi0;
    double *dCm_dpsi0 = cell->dCm_dpsi0;
    double *total_matric = cell->total_matric;
    double *dCs_dtheta = energy->dCs_dtheta;
    double *dwat_dpsi0 = cell->dwat_dpsi0;
    double *dtheta_dpsi = cell->dtheta_dpsi;
    double *dkappa_dT = energy->dkappa_dT;
    double *dkappa_dwat = energy->dkappa_dwat;
    double *excess_ice = cell->excess_ice;
    double *zc_soil = soil_con->zc_soil;
    double *Zsum_soil = soil_con->Zsum_soil;
    double *Zsum_snow = snow->Zsum_snow;
    double *soil_pore = soil_con->soil_pore;
    double *kappa_node = energy->kappa_node;
    double *kappa_int = energy->kappa_int;
    double *enthalpy = energy->enthalpy;
    double *dtheta_dwat = snow->dtheta_dwat;
    double *last_totmatric = cell->last_totmatric;
    double *dcompress_dpsi = cell->dcompress_dpsi;

    // 计算雪的热导率和热容量
    for (i = 0; i < Nsnow; i++) {
        double air = 1.0 - theta_ice[i] - theta_liq[i];
        Cs_node[i] = max(param.TOL_A, (pack_ice[i] * CONST_CPICE +
                    pack_liq[i] * CONST_CPFWICE) / (dz_snow[i] * coverage));
        if (air > 0.0) {
            // 显热贡献
            Cs_node[i] += CONST_RHODAIR * CONST_CPDAIR * air;
            // 潜热贡献
            svp_flags(pack_T[i], pressure,
                        NULL, &qsaT,
                        NULL, &qsdT, 
                        QSAT | QSDT);
                        
            double air_density = pressure / (CONST_RDAIR * pack_T[i]);
            double dair_dT = -air_density / pack_T[i];
            double drhodT = qsdT * air_density + qsaT * dair_dT;
            
            if (pack_T[i] < CONST_TKFRZ) {
                Cs_node[i] += air * CONST_LATSUB * drhodT;
            }
            else {
                Cs_node[i] += air * CONST_LATVAP * drhodT;
            }
        }

        double difft = pack_T[i] - CONST_TKFRZ;
        double integral = 1.0 / param.SNOW_FRZ_SCALE * atan(param.SNOW_FRZ_SCALE * difft);
        Cm_node[i] = coef_snowA * (difft - integral) + coef_snowB * integral;
        dCm_dT[i] = coef_snowA * (1.0 - dtheta_dwat[i]) + coef_snowB * dtheta_dwat[i];
        
        dCs_dtheta[i] = coef_snowC * dtheta_dwat[i] - coef_snowA;
        if (pack_T[i] < CONST_TKFRZ) {
            dCs_dT[i] = coef_snowC * dtheta_dT[i];
        }
        else {
            dCs_dT[i] = 0.0;
        }

        // 计算雪层的焓的温度分量
        enthalpy[i] = snow_enthalpy(difft, integral, theta_moist[i]);

        // 计算雪的热导率和热容量的偏导数
        dThetaIce_dT = -dtheta_dT[i] * RHO_RATIO;
        dThetaIce_dwat = (1.0 - dtheta_dwat[i]) * RHO_RATIO;
        kappa_node[i] = CONST_KDAIR + (7.75e-5 * snow_density[i] + 1.105e-6 * 
                        snow_density[i] * snow_density[i]) * (CONST_KICE - CONST_KDAIR);

        // Derivatives of thermal conductivity
        double dkappa_dThetaIce = (7.75e-5 + 2.0 * 1.105e-6 * CONST_RHOICE * theta_ice[i]) *
                                CONST_RHOICE * (CONST_KICE - CONST_KDAIR);
        dkappa_dT[i] = dkappa_dThetaIce * dThetaIce_dT;
        dkappa_dwat[i] = dkappa_dThetaIce * dThetaIce_dwat;
    }

    // 计算表层热导率和热容量
    size_t tmp_Nsnow = Nsnow;
    if (h2osfc > param.TOL_A) {
        if (cell->IS_GLAC) {
            // 计算冰川热属性
            double h2osfc_ice = cell->h2osfc_ice;
            double h2osfc_liq = cell->h2osfc_liq;
            double h2osfc_T = cell->h2osfc_T;
            Cs_node[Nsnow] = h2osfc_ice * CONST_RHOICE * 
                    CONST_CPICE + h2osfc_liq * CONST_RHOFW * CONST_CPFWICE;
            enthalpy[Nsnow] = (h2osfc_ice * CONST_CPICE + h2osfc_liq * CONST_CPFWICE) * 
                              (h2osfc_T - CONST_TKFRZ) - h2osfc_ice * CONST_LATSUB;
            kappa_node[Nsnow] = 9.828 * exp(-0.0057 * h2osfc_T);
        }
        else if (cell->IS_WET) {
            Cs_node[Nsnow] = CONST_CPFWICE;
            kappa_node[Nsnow] = CONST_KFWICE;
        }
        if (Cs_node[Nsnow] < param.TOL_A || kappa_node[Nsnow] < param.TOL_A) {
            Cs_node[Nsnow] = param.TOL_A;
            kappa_node[Nsnow] = param.TOL_A;
        }
        tmp_Nsnow++;
    }

    // 计算土壤热导率和热容量
    double dkappa_dice, dkappa_dliq;
    for (i = 0; i < Nsoil; i++) {
        nidx = tmp_Nsnow + i;
        double dTfrz_dpsi0 = 0.0;
        double soil_tkfrz = calc_tkfrz(total_matric[i], &dTfrz_dpsi0);

        if (soil_T[i] < soil_tkfrz) {
            dThetaLiq_dwat = 0.0;
            dThetaIce_dwat = dtheta_dpsi[i];
        }
        else {
            dThetaLiq_dwat = dtheta_dpsi[i];
            dThetaIce_dwat = 0.0;
        }
             
        // 计算土壤压缩性
        soil_compress(liq[i], ice[i], Wsat_node[i], total_matric[i],
                      last_totmatric[i], &compress[i], &dcompress_dpsi[i]);

        // 土壤节点体积热容
        Cs_node[nidx] = volumetric_heat_capacity(soil_pore[i],
                                                 liq[i], ice[i],
                                                 soil_T[i], 
                                                 Cs_soil[i], 
                                                 matric[i],
                                                 pressure,
                                                 excess_ice[i]);
        // 土壤节点导热率
        kappa_node[nidx] = soil_conductivity(liq[i], ice[i],
                                             soil_pore[i], 
                                             excess_ice[i],
                                             TK_VLMT[i],
                                             TK_Wairdry[i],
                                             wet_soilnum[i],
                                             wet_soilden[i],
                                             dry_soilnum[i],
                                             dry_soilden[i],
                                             &dkappa_dliq, 
                                             &dkappa_dice);
        // 计算土壤热导率的偏导数
        dkappa_dwat[nidx] = dkappa_dliq * dThetaLiq_dwat + dkappa_dice * dThetaIce_dwat;
        dkappa_dT[nidx] = (dkappa_dliq - dkappa_dice) * dtheta_dT[nidx];

        // 计算土壤体积热容量的偏导数
        double difft = soil_T[i] - CONST_TKFRZ;
        if (soil_T[i] < soil_tkfrz) {
            dCs_dtheta[nidx] = coef_cold; // not used
            Cm_node[nidx] = -RHO_DAIR_CPDAIR * difft + RHO_ICE_CPICE * 
                        (soil_T[i] - soil_tkfrz) + RHO_FW_CPFWICE * (soil_tkfrz - CONST_TKFRZ);
            dCm_dT[nidx] = coef_cold;

            dCm_dpsi0[i] = coef_latent * dTfrz_dpsi0;
            dCs_dpsi0[i] = coef_cold * dwat_dpsi0[i];
            dCs_dT[nidx] = coef_latent * dtheta_dT[nidx];
        }
        else {
            dCs_dtheta[nidx] = coef_warm; // not used
            Cm_node[nidx] = coef_warm * difft;
            dCm_dT[nidx] = coef_warm;
            dCm_dpsi0[i] = 0.0;
            dCs_dpsi0[i] = coef_warm * dwat_dpsi0[i];
            dCs_dT[nidx] = 0.0;
        }

        // 计算土层的焓的温度分量
        enthalpy[nidx] = soil_enthalpy(i, soil_tkfrz, cell, soil_con);
    }

    // 计算界面热导率（调和平均）
    double dKint_dTa, dKint_dTb;
    double dKint_dWa, dKint_dWb;
    for (i = 0; i < Nnode - 1; i++) {
        if (i < Nsnow) {
            /* 雪层内部界面 */
            dzp = zc_snow[i+1] - zc_snow[i];
            zdn = Zsum_snow[i] - zc_snow[i];       /* 界面上节点距离 */   
            zdp = zc_snow[i+1] - Zsum_snow[i];     /* 界面到下节点距离 */
        }
        else {
            /* 土壤层内部界面 */
            nidx = i - tmp_Nsnow;
            zdn = Zsum_soil[nidx] - zc_soil[nidx];
            zdp = zc_soil[nidx+1] - Zsum_soil[nidx];
            dzp = zc_soil[nidx+1] - zc_soil[nidx];
        }
        
        denom = kappa_node[i] * zdp + kappa_node[i+1] * zdn;
        double denom2 = denom * denom;

        /* 调和平均公式 */
        if (kappa_node[i] + kappa_node[i+1] > param.TOL_A) {
            kappa_int[i] = kappa_node[i] * kappa_node[i+1] / denom; // 等效热导系数[W/m2/K]
            dKint_dTa = kappa_node[i+1] * kappa_node[i+1] * zdn / denom2 * dkappa_dT[i];
            dKint_dTb = kappa_node[i] * kappa_node[i] * zdp / denom2 * dkappa_dT[i+1];
            dKint_dWa = kappa_node[i+1] * kappa_node[i+1] * zdn / denom2 * dkappa_dwat[i];
            dKint_dWb = kappa_node[i] * kappa_node[i] * zdp / denom2 * dkappa_dwat[i+1];
        } 
        else {
            /* 加权平均公式 */
            kappa_int[i] = (kappa_node[i] * zdn + kappa_node[i+1] * zdp) / dzp;
            dKint_dTa = zdn / dzp * dkappa_dT[i];
            dKint_dTb = zdp / dzp * dkappa_dT[i+1];
            dKint_dWa = zdn / dzp * dkappa_dwat[i];
            dKint_dWb = zdp / dzp * dkappa_dwat[i+1];
        }

        // 计算在层间界面处相对于上层和下层状态的通量导数
        dEdW_left[i]  = -dKint_dWa * (T[i+1] - T[i]);
        dEdW_right[i] = -dKint_dWb * (T[i+1] - T[i]);
        dEdT_left[i]  = -dKint_dTa * (T[i+1] - T[i]) + kappa_int[i];
        dEdT_right[i] = -dKint_dTb * (T[i+1] - T[i]) - kappa_int[i];
    }

    // 底部零通量边界
    if (options.NOFLUX) {
        nidx = cell->Nnode - 1;
        kappa_int[nidx]  = 0.0;
        dEdW_left[nidx]  = 0.0;
        dEdW_right[nidx] = 0.0;
        dEdT_left[nidx]  = 0.0;
        dEdT_right[nidx] = 0.0;
    }
}