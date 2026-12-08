/******************************************************************************
* @section DESCRIPTION
*
* Calculate the soil thermal conductivity, volumetric heat capacity, enthalpy
* and other soil properties.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief    Soil thermal conductivity calculated using de Vries's method.
*
* @note     Reference: Farouki, O.T., "Thermal Properties of Soils" 1986
*               Chapter 7: Methods for Calculating the Thermal Conductivity
*               of Soils
******************************************************************************/
double
soil_conductivity(double  liq,
                  double  ice,
                  double  soil_pore,
                  double  excess_ice,
                  double  TK_VLMT,
                  double  TK_Wairdry,
                  double  wet_soilnum,
                  double  wet_soilden,
                  double  dry_soilnum,
                  double  dry_soilden,
                  double *dTK_dliq,
                  double *dTK_dice)
{    
    double air_raw = soil_pore - liq - ice - excess_ice;
    double air = max(air_raw, 0.0);
    double dair_dliq = (air_raw > 0.0) ? -1.0 : 0.0;
    double dair_dice = (air_raw > 0.0) ? -1.0 : 0.0;
    
    // 根据含水量选择计算方法
    double TK;
    (*dTK_dliq) = 0.0;
    (*dTK_dice) = 0.0;
    
    if (liq > TK_VLMT) {
        // 空气的形状因子随含水量变化
        double GAAIR = 0.035 + 0.298 * (liq - TK_VLMT) / (soil_pore - TK_VLMT);
        double dGAAIR_dliq = 0.298 / (soil_pore - TK_VLMT);
        double W_air = devries_weight(CONST_KFWICE, CONST_KDAIR, GAAIR);
        
        // 湿润条件下的权重因子
        double dW_air_dliq = devries_weight_dga(CONST_KFWICE, CONST_KDAIR, GAAIR) * dGAAIR_dliq;
        // 加权平均
        double numer = wet_soilnum + 
                       liq * CONST_KFWICE +  // W_liq = 1
                       ice * CONST_KICE +    // W_ice = 1
                       W_air * air * CONST_KDAIR;
        
        double denom = wet_soilden + liq + ice + W_air * air;
        
        TK = numer / denom;
        // 热导率对水含量的导数
        double dnumer_dliq = CONST_KFWICE + 
                             W_air * dair_dliq * CONST_KDAIR + 
                             dW_air_dliq * air * CONST_KDAIR;
        double ddenom_dliq = 1.0 + W_air * dair_dliq + dW_air_dliq * air;
        (*dTK_dliq) = (dnumer_dliq - TK * ddenom_dliq) / denom;
        // 热导率对冰含量的导数
        double dnumer_dice = CONST_KICE + W_air * dair_dice * CONST_KDAIR;
        double ddenom_dice = 1.0 + W_air * dair_dice;
        (*dTK_dice) = (dnumer_dice - TK * ddenom_dice) / denom;
    } 
    else {        
        // 干燥时的空气体积 = 总孔隙度 - 冰
        double V_air_dry_raw = soil_pore - ice - excess_ice;
        double V_air_dry = max(V_air_dry_raw, 0.0);
        double dVairdry_dice = (V_air_dry_raw > 0.0) ? -1.0 : 0.0;
        
        double numer_dry = dry_soilnum + 
                           ice * CONST_KICE +
                           TK_Wairdry * V_air_dry * CONST_KDAIR;
        
        double denom_dry = dry_soilden + ice +
                           TK_Wairdry * V_air_dry;
        
        double TK_dry = 1.25 * numer_dry / denom_dry;
        // 干燥状态下对冰含量的导数
        double dnumer_dice_dry = CONST_KICE +
                                 TK_Wairdry * dVairdry_dice * CONST_KDAIR;

        double ddenom_dice_dry = 1.0 + TK_Wairdry * dVairdry_dice;

        double dTKdry_dice = (dnumer_dice_dry - TK_dry * ddenom_dice_dry) / denom_dry;
        
        // 计算 TK_VLMT 状态下的湿润公式热导率
        double V_air_vlmt_raw = soil_pore - TK_VLMT - ice - excess_ice;
        double V_air_vlmt = max(V_air_vlmt_raw, 0.0);
        double dVairvlmt_dice = (V_air_vlmt_raw > 0.0) ? -1.0 : 0.0;
        double GAAIR_vlmt = 0.035;
        double W_air_vlmt = devries_weight(CONST_KFWICE, CONST_KDAIR, GAAIR_vlmt);

        double numer_wet_vlmt = wet_soilnum + 
                                TK_VLMT * CONST_KFWICE +
                                ice * CONST_KICE +
                                W_air_vlmt * V_air_vlmt * CONST_KDAIR;

        double denom_wet_vlmt = wet_soilden + TK_VLMT + ice + W_air_vlmt * V_air_vlmt;

        double TK_wet_vlmt = numer_wet_vlmt / denom_wet_vlmt;

        double dnumer_dice_wet = CONST_KICE + W_air_vlmt * dVairvlmt_dice * CONST_KDAIR;
        double ddenom_dice_wet = 1.0 + W_air_vlmt * dVairvlmt_dice;
        double dTKwet_vlmt_dice = (dnumer_dice_wet - TK_wet_vlmt * ddenom_dice_wet) / denom_wet_vlmt;

        // 平滑过渡
        double delta_liq = 0.1 * TK_VLMT;
        double liq_start = TK_VLMT - delta_liq;

        if (liq <= liq_start) {
            TK = TK_dry;
            (*dTK_dliq) = 0.0;
            (*dTK_dice) = dTKdry_dice;
        }
        else {
            double x = (liq - liq_start) / delta_liq;
            double S = x * x * (3.0 - 2.0 * x);
            double dS_dliq = 6.0 * x * (1.0 - x) / delta_liq;

            TK = (1.0 - S) * TK_dry + S * TK_wet_vlmt;
            (*dTK_dliq) = dS_dliq * (TK_wet_vlmt - TK_dry);
            (*dTK_dice) = (1.0 - S) * dTKdry_dice + S * dTKwet_vlmt_dice;
        }
    }

    // 热导率上下限截断
    if (TK < CONST_KDAIR) {
        TK = CONST_KDAIR;
        (*dTK_dliq) = 0.0;
        (*dTK_dice) = 0.0;
    }
    if (TK > CONST_KQUARTZ) {
        TK = CONST_KQUARTZ;
        (*dTK_dliq) = 0.0;
        (*dTK_dice) = 0.0;
    }
    
    return TK;
}

/******************************************************************************
* @brief    This subroutine calculates the weight of the effective thermal 
            conductivity for each component in the porous medium.
******************************************************************************/
double 
devries_weight(double lambda0, 
               double lambda1,
               double ga) 
{
    double ratio = lambda1 / lambda0 - 1.0;
    double term1 = 2.0 / 3.0 / (1.0 + ratio * ga);
    double term2 = 1.0 / 3.0 / (1.0 + ratio * (1.0 - 2.0 * ga));
    return term1 + term2;
}

/******************************************************************************
* @brief    This subroutine calculates the weight of the effective thermal 
            conductivity for each component in the porous medium.
******************************************************************************/
double
devries_weight_dga(double lambda0, 
                   double lambda1,
                   double ga)
{
    double ratio = lambda1 / lambda0 - 1.0;
    double term1 = 1.0 + ratio * ga;
    double term2 = 1.0 + ratio * (1.0 - 2.0 * ga);
    return -(2.0 / 3.0) * ratio / (term1 * term1) + 
            (2.0 / 3.0) * ratio / (term2 * term2);
}

/******************************************************************************
* @brief    This subroutine calculates the soil volumetric heat capacity
            based on the fractional volume of its component parts.
******************************************************************************/
double
volumetric_heat_capacity(double soil_pore,
                         double liq,
                         double ice,
                         double soil_T,
                         double Cs_soil,
                         double matric,
                         double pressure,
                         double excess_ice)
{
    // 初始化变量
    double Cs = 0.0;
    double esat_T = 0.0;
    double qsdT = 0.0;
    double qsaT = 0.0;
    double air = max(0.0, soil_pore - liq - ice - excess_ice);

    // Constant values are volumetric heat capacities in J/m^3/K
    Cs = Cs_soil;                                           // soil
    Cs += CONST_CPFWICE * liq * CONST_RHOFW;                // liquid water
    Cs += CONST_CPDAIR * air * CONST_RHODAIR;               // air
    Cs += CONST_CPICE * ice * CONST_RHOICE;                 // ice
    if (excess_ice > 0.0) {
        Cs += CONST_CPICE * excess_ice * CONST_RHOICE;      // excess ice
    }
    if (matric < 0.0 && air > 0.0) {
        double rel_humid = exp(CONST_MWWV * CONST_G / CONST_RGAS / soil_T * matric);
        // 潜热贡献
        svp_flags(soil_T, pressure,
                  &esat_T, &qsaT, 
                  NULL, &qsdT, 
                  ESAT | QSAT | QSDT);
        double e_actual = esat_T * rel_humid;
        double air_density = (pressure - 0.378 * e_actual) / (CONST_RDAIR * soil_T);
        double dair_dT = -air_density / soil_T;  // 理想气体近似
        double sat_vap_dens_dT = qsdT * air_density + qsaT * dair_dT;
        Cs += air * CONST_LATVAP * rel_humid * sat_vap_dens_dT;
    }

    return (Cs);
}

/******************************************************************************
* @brief    This subroutine sets the thermal node soil parameters to constant
*           values based on those defined for the current grid cells soil type.
*           Thermal node propertiers for the energy balance solution are also
*           set (these constants are used to reduce the solution time required
*           within each iteration).
******************************************************************************/
void
set_node_parameters(size_t  Nbedrock,
                    double *depth,
                    double *Zsum_soil,
                    double *array_node,
                    double *array_layer)
{
    extern option_struct options;

    size_t  nidx, lidx;
    char PAST_BOTTOM = false;
    lidx = 0;
    double Lsum = 0.;
    size_t Nlayer = options.Nlayer;

    /* set node parameters */
    for (nidx = 0; nidx < Nbedrock - 1; nidx++) {
        if (Zsum_soil[nidx] == Lsum + depth[lidx] && nidx != 0 && lidx !=
            Nlayer - 1) {
            /* node on layer boundary */
            array_node[nidx] = (array_layer[lidx] + array_layer[lidx+1]) / 2.0;
        }
        else {
            /* node completely in layer */
            array_node[nidx] = array_layer[lidx];
        }
        if (Zsum_soil[nidx] > Lsum + depth[lidx] && !PAST_BOTTOM) {
            Lsum += depth[lidx];
            lidx++;
            if (lidx == Nlayer) {
                PAST_BOTTOM = true;
                lidx = Nlayer - 1;
            }
        }
    }
}

/******************************************************************************
* @brief    This subroutine determines the moisture and ice contents of each
*           soil thermal node based on the current node temperature and layer
*           moisture content.  Thermal conductivity and volumetric heat
*           capacity are then estimated for each node based on the division of
*           moisture contents.
******************************************************************************/
int
distribute_node_moisture_properties(energy_bal_struct *energy,
                                    cell_data_struct  *cell,
                                    snow_data_struct  *snow,
                                    soil_con_struct   *soil_con)
{
    extern option_struct     options;
    size_t i, nidx;
    size_t Nsnow = snow->Nsnow;
    size_t Nsoil = cell->Nsoil;
    double *moist = cell->moist;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *soil_T = cell->soil_T;
    double *pack_T = snow->pack_T;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *theta_moist = snow->theta_moist;
    double *Wsat_node = soil_con->Wsat_node;
    double *soil_porosity = cell->soil_porosity;
    double *matric = cell->matric;
    double *dtheta_dT = energy->dtheta_dT;
    double *excess_ice = cell->excess_ice;
    double *total_matric = cell->total_matric;
    double *dFracLiq_dT = energy->dFracLiq_dT;

    /* Initialize snow liquid water and ice */
    for (i = 0; i < Nsnow; i++) {
        if (pack_T[i] < CONST_TKFRZ) {
            dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, pack_T[i], 0.0);
            dtheta_dT[i] = dFracLiq_dT[i] * theta_moist[i];            
        }
        else {
            dtheta_dT[i] = 0.0;
            dFracLiq_dT[i] = 0.0;            
        }

        theta_liq[i] = theta_moist[i] *
                        SnowFreezingCurve(SNOWLIQ_FLAG,
                                            pack_T[i], 0.0);
        theta_ice[i] = theta_moist[i] *
                        (1.0 - theta_liq[i] / theta_moist[i]) *
                        (CONST_RHOFW / CONST_RHOICE);
    }

    /* Initialize soil liquid water and ice */
    for (i = 0; i < Nsoil; i++) {
        if (cell->IS_GLAC) {
            ice[i] = 1.0;
            liq[i] = 0.0;
            moist[i] = 1.0;
            soil_porosity[i] = 0.0;
            matric[i] = 0.0;
            excess_ice[i] = 0.0;
            total_matric[i] = 0.0;
        }
        else {
            nidx = i + Nsnow;
            total_matric[i] = SoilWaterRetentionCurve(MATRIC_FLAG, i, moist[i], 
                                                      0.0, 0.0, soil_con);
            double soil_tkfrz = calc_tkfrz(total_matric[i], NULL);
            if (soil_T[i] < soil_tkfrz) {
                dtheta_dT[nidx] = SoilWaterRetentionCurve(DW_DT_FLAG, i, 0.0,
                                                          0.0, soil_T[i], soil_con);
                dFracLiq_dT[nidx] = dtheta_dT[nidx] / moist[i];
                /* compute moisture and ice contents */
                liq[i] = frozen_soil(i, soil_tkfrz,
                                        soil_T[i], 
                                        moist,
                                        soil_con);
                ice[i] = (moist[i] - liq[i]) * CONST_RHOFW / CONST_RHOICE;
                if (ice[i] < 0) {
                    ice[i] = 0;
                }
            }
            else {
                dtheta_dT[nidx] = 0.0;
                dFracLiq_dT[nidx] = 0.0;            
                liq[i] = moist[i];
                ice[i] = 0.0;
            }

            // 计算有效孔隙度和过量冰含量
            double total_vol = liq[i] + ice[i];
            if (total_vol > Wsat_node[i]) {
                excess_ice[i] = total_vol - Wsat_node[i];
                ice[i] = Wsat_node[i] - liq[i];
                soil_porosity[i] = 0.0;
            } 
            else {
                excess_ice[i] = 0.0;
                soil_porosity[i] = Wsat_node[i] - ice[i];
                if (soil_porosity[i] < 0.0) {
                    soil_porosity[i] = 0.0;
                }
            }
            // 计算土壤基质势
            matric[i] = SoilWaterRetentionCurve(MATRIC_FLAG, i, liq[i], 
                                                0.0, 0.0, soil_con);
        }
    }

    return (0);
}

/******************************************************************************
* @brief    This subroutine calculates soil porocity and The volumetric 
            fractions of soil solids needed for soil parameter estimations.
******************************************************************************/
int
calc_solids_fractions(soil_con_struct *soil_con)
{
    // 定义常数
    const double V_pores_gravel = 0.24;  
    const double BD_organic = 1.3;   // g/cm3
    const double BD_mineral = 2.71;  // g/cm3
    const double BD_gravel = 2.80;   // g/cm3
    // 定义指针
    double *TK_VLMT = soil_con->TK_VLMT;
    double *TK_Wairdry = soil_con->TK_Wairdry;
    double *wet_soilnum = soil_con->wet_soilnum;
    double *wet_soilden = soil_con->wet_soilden;
    double *dry_soilnum = soil_con->dry_soilnum;
    double *dry_soilden = soil_con->dry_soilden;
    double *Cs_soil = soil_con->Cs_soil;
    double *vol_clay = soil_con->vol_clay;
    double *vol_sand = soil_con->vol_sand;
    double *vol_silt = soil_con->vol_silt;
    double *vol_gravel = soil_con->vol_gravel;
    double *vol_organic = soil_con->vol_organic;
    double *clay_node = soil_con->clay_node; 
    double *sand_node = soil_con->sand_node;
    double *silt_node = soil_con->silt_node;
    double *soil_pore = soil_con->soil_pore;
    double *gravel_node = soil_con->gravel_node;
    double *organic_node = soil_con->organic_node;
    double *bulk_dens_avg = soil_con->bulk_dens_avg;
    double *bulk_dens_node = soil_con->bulk_dens_node;

    for (size_t i = 0; i < soil_con->Nbedrock - 1; i++) {
        double wf_om_fine = 1.724 * organic_node[i];
        // double vf_om_fine = min(wf_om_fine * bulk_dens_node[i] / BD_organic, 1.0);
        vol_gravel[i] = gravel_node[i] * (1.0 - V_pores_gravel);
        bulk_dens_avg[i] = (1.0 - vol_gravel[i] / (1.0 - V_pores_gravel)) * 
                            bulk_dens_node[i] + vol_gravel[i] * BD_gravel;

        double wf_gravel = vol_gravel[i] * BD_gravel / bulk_dens_avg[i];
        double wf_sand = sand_node[i] * (1.0 - wf_om_fine) * (1.0 - wf_gravel);
        double wf_silt = silt_node[i] * (1.0 - wf_om_fine) * (1.0 - wf_gravel);
        double wf_clay = clay_node[i] * (1.0 - wf_om_fine) * (1.0 - wf_gravel);
        double wf_organ = wf_om_fine * (1.0 - wf_gravel);
        
        // 各组分在全土中的体积分数（固相）
        vol_sand[i] = wf_sand * bulk_dens_avg[i] / BD_mineral;
        vol_clay[i] = wf_clay * bulk_dens_avg[i] / BD_mineral;
        vol_silt[i] = wf_silt * bulk_dens_avg[i] / BD_mineral;
        vol_organic[i] = wf_organ * bulk_dens_avg[i] / BD_organic;
        double BD_particle_inv = wf_gravel / BD_gravel +
                (1.0 - wf_gravel) * ((1.0 - wf_om_fine) / BD_mineral + wf_om_fine / BD_organic);
        double BD_particle = 1.0 / BD_particle_inv;

        // 土壤孔隙度
        soil_pore[i] = 1.0 - bulk_dens_avg[i] * BD_particle_inv;
        if (soil_pore[i] <= 0.0) {
            log_err("Error: negative soil porosity. bulk density = %.4f, particle density = %.4f", 
                    bulk_dens_avg[i], BD_particle);
        }

        // 一致性检查
        double error = vol_gravel[i] + vol_organic[i] + vol_sand[i] + 
                       vol_clay[i] + vol_silt[i] - (1.0 - soil_pore[i]);
        if (fabs(error) > 1.0e-3) {
            log_err("Error in soil volumetric calculation at layer %zu: "
                    "sum of solid volume fractions minus (1 - porosity) = %.6f, ", i, error);
        }

        // 预计算土壤热导率中不随时间变化的部分
        soil_conductivity_init(clay_node[i], sand_node[i],
                               vol_sand[i], vol_silt[i],
                               vol_clay[i], vol_organic[i],
                               vol_gravel[i], 
                               &TK_VLMT[i],
                               &TK_Wairdry[i],
                               &wet_soilnum[i], 
                               &wet_soilden[i],
                               &dry_soilnum[i],
                               &dry_soilden[i]);

        // 预计算土壤体积热容量中不随时间变化的部分 [J/m^3/K]
        Cs_soil[i] = BD_gravel * GRAMS_PER_KG * vol_gravel[i] * CONST_CPGRAVEL +       // gravel
                     BD_mineral * GRAMS_PER_KG * (vol_sand[i] + vol_silt[i] + vol_clay[i]) * CONST_CPMINE +  // mineral
                     BD_organic * GRAMS_PER_KG * vol_organic[i] * CONST_CPORGANIC;     // organic 
    }

    return (0);
}

/******************************************************************************
* @brief    This subroutine calculates soil porocity and The volumetric 
            fractions of soil solids needed for soil parameter estimations.
******************************************************************************/
int
soil_conductivity_init(double  clay_node,
                       double  sand_node,
                       double  vol_sand,
                       double  vol_silt,
                       double  vol_clay,
                       double  vol_organic,
                       double  vol_gravel,
                       double *TK_VLMT,
                       double *TK_Wairdry,
                       double *wet_soilnum,
                       double *wet_soilden,
                       double *dry_soilnum,
                       double *dry_soilden)
{
    // 形状因子
    const double GA_QUARTZ = 0.144;   // 沙粒形状因子
    const double GA_SILT   = 0.144;   // 粉粒形状因子
    const double GA_CLAY   = 0.125;   // 黏土形状因子
    const double GA_OM     = 0.5;     // 有机质形状因子
    const double GA_ROCK   = 0.333;   // 岩石形状因子

    // 湿润公式
    double W_quartz_wet = devries_weight(CONST_KFWICE, CONST_KQUARTZ,  GA_QUARTZ);
    double W_silt_wet   = devries_weight(CONST_KFWICE, CONST_KSILT,    GA_SILT);
    double W_clay_wet   = devries_weight(CONST_KFWICE, CONST_KCLAY,    GA_CLAY);
    double W_om_wet     = devries_weight(CONST_KFWICE, CONST_KORGANIC, GA_OM);
    double W_rock_wet   = devries_weight(CONST_KFWICE, CONST_KGRAVEL,  GA_ROCK);
    // 湿润公式分子
    (*wet_soilnum) = W_quartz_wet * vol_sand    * CONST_KQUARTZ +
                     W_silt_wet   * vol_silt    * CONST_KSILT   +
                     W_clay_wet   * vol_clay    * CONST_KCLAY   +
                     W_om_wet     * vol_organic * CONST_KORGANIC +
                     W_rock_wet   * vol_gravel  * CONST_KGRAVEL;
    // 湿润公式分母
    (*wet_soilden) = W_quartz_wet * vol_sand +
                     W_silt_wet   * vol_silt +
                     W_clay_wet   * vol_clay +
                     W_om_wet     * vol_organic +
                     W_rock_wet   * vol_gravel;

    // 干燥公式
    double W_quartz_dry = devries_weight(CONST_KDAIR, CONST_KQUARTZ,  GA_QUARTZ);
    double W_silt_dry   = devries_weight(CONST_KDAIR, CONST_KSILT,    GA_SILT);
    double W_clay_dry   = devries_weight(CONST_KDAIR, CONST_KCLAY,    GA_CLAY);
    double W_om_dry     = devries_weight(CONST_KDAIR, CONST_KORGANIC, GA_OM);
    double W_rock_dry   = devries_weight(CONST_KDAIR, CONST_KGRAVEL,  GA_ROCK);
    // 干燥公式分子
    (*dry_soilnum) = W_quartz_dry * vol_sand    * CONST_KQUARTZ +
                     W_silt_dry   * vol_silt    * CONST_KSILT   +
                     W_clay_dry   * vol_clay    * CONST_KCLAY   +
                     W_om_dry     * vol_organic * CONST_KORGANIC +
                     W_rock_dry   * vol_gravel  * CONST_KGRAVEL;
    // 干燥公式分母
    (*dry_soilden) = W_quartz_dry * vol_sand +
                     W_silt_dry   * vol_silt +
                     W_clay_dry   * vol_clay +
                     W_om_dry     * vol_organic +
                     W_rock_dry   * vol_gravel;

    // 干燥空气权重（GAAIR = 0.035 固定）
    (*TK_Wairdry) = devries_weight(CONST_KFWICE, CONST_KDAIR, 0.035);

    // VLMT 与平滑过渡参数
    (*TK_VLMT) = 0.10 + 0.2 * clay_node - 0.1 * sand_node;
    (*TK_VLMT) = min(0.15, max(0.05, (*TK_VLMT)));

    return(0);
}

/******************************************************************************
* @brief    This subroutine compute the critical temperature above which 
*           all water is unfrozen.
******************************************************************************/
double
calc_tkfrz(double     total_matric,
           double    *dT_dpsi)
{
    double tmp_tkfrz = 0.0;

    if (total_matric < 0.0) {
        double A = CONST_LATICE / CONST_G;
        tmp_tkfrz = CONST_TKTRIP * total_matric / (A - total_matric) + CONST_TKTRIP;
        if (dT_dpsi != NULL) {
            double denom = A - total_matric;
            (*dT_dpsi) = CONST_TKTRIP * A / (denom * denom);
        }
    } 
    else {
        tmp_tkfrz = CONST_TKTRIP;
        if (dT_dpsi != NULL) {
            *dT_dpsi = 0.0;
        }
    }

    return (tmp_tkfrz);
}

/******************************************************************************
* @brief    This subroutine compute the soil compressibility (-) and its 
*           derivative with respect to matric head (m-1).           
******************************************************************************/
int
soil_compress(double  liq,
              double  ice,
              double  Wsat_node,
              double  matric,
              double  last_matric,
              double *compress,
              double *dcompress_dpsi)
{
    extern parameters_struct param;
    
    (*dcompress_dpsi) = param.SOIL_SPECSTORE * (liq + ice) / Wsat_node;
    (*compress) = (matric - last_matric) * (*dcompress_dpsi);

    return (0);
}

/******************************************************************************
* @brief    This subroutine computes the temperature component of soil layer
*           enthalpy (J m-3) using the hypergeometric-function formulation.
******************************************************************************/
double
soil_enthalpy(size_t            nidx,
              double            Tfrz,
              cell_data_struct *cell,
              soil_con_struct  *soil_con)
{
    // 定义常数
    double int_unf, int_frzlow, int_frzupp;
    double arg, gauss_hg_T, xConst, psiLiq;
    double enthTemp = 0.0;
    double enthliq, enthice;
    double liq = cell->liq[nidx];
    double ice = cell->ice[nidx];
    double excess_ice = cell->excess_ice[nidx];
    double soil_T = cell->soil_T[nidx];
    double moist = cell->moist[nidx];
    double matric = cell->matric[nidx];
    double difft = soil_T - CONST_TKFRZ;
    double diff0 = Tfrz - CONST_TKFRZ;
    double Cs_soil = soil_con->Cs_soil[nidx];
    double Wsat_node = soil_con->Wsat_node[nidx];
    double Wpwp_node = soil_con->Wpwp_node[nidx];
    double expt_node = soil_con->expt_node[nidx];
    double mpar_node = soil_con->mpar_node[nidx];
    double alpha_node = soil_con->alpha_node[nidx];
    double soil_pore = soil_con->soil_pore[nidx];

    // 未冻结条件下的焓值
    if (soil_T >= Tfrz) {
        enthliq = CONST_RHOFW * CONST_CPFWICE * moist * difft;
        enthice = 0.0;
    }
    else {
        int_unf = diff0 * moist;
        /* lower limit of integral: from Tfreeze to Tcrit */
        if (diff0 < 0.0) {
            arg = pow(alpha_node * fabs(matric), expt_node);
            gauss_hg_T = gauss_hyp_wrapper(mpar_node, 1.0 / expt_node,
                                           1.0 + 1.0 / expt_node, -arg);
            int_frzlow = diff0 * ((Wsat_node - Wpwp_node) * gauss_hg_T + Wpwp_node);
        }
        else {
            int_frzlow = 0.0;
        }

        /* upper limit of integral: from Tfreeze to T */
        xConst = CONST_LATICE / (CONST_G * CONST_TKFRZ); /* m K-1 */
        psiLiq = xConst * difft;
        arg = pow(alpha_node * fabs(psiLiq), expt_node);
        gauss_hg_T = gauss_hyp_wrapper(mpar_node, 1.0 / expt_node,
                                       1.0 + 1.0 / expt_node, -arg);
        int_frzupp = difft * ((Wsat_node - Wpwp_node) * gauss_hg_T + Wpwp_node);

        enthliq = CONST_RHOFW * CONST_CPFWICE *
                  (int_unf + int_frzupp - int_frzlow);
        enthice = CONST_RHOICE * CONST_CPICE *
                  (moist * difft - (int_unf + int_frzupp - int_frzlow));
    }
    // 土壤固体组分的焓值
    double enthsoil = Cs_soil * difft;
    // 空气组分的焓值
    double air = max(0.0, soil_pore - liq - ice - excess_ice);    
    double enthair = CONST_RHODAIR * CONST_CPDAIR * air * difft;

    enthTemp = enthliq + enthice + enthsoil + enthair;

    return (enthTemp);
}

/******************************************************************************
* @brief    This subroutine computes compute the liquid water matric potential
*         (and the derivatives w.r.t. total matric potential and temperature).
******************************************************************************/
int
liquidhead(size_t             Nsnow,
           energy_bal_struct *energy,
           cell_data_struct  *cell,
           soil_con_struct   *soil_con)
{
    // 初始化
    extern parameters_struct param;
    size_t i, nidx;
    size_t Nsoil = cell->Nsoil;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *matric = cell->matric;
    double *dpsi_dT = cell->dpsi_dT;
    double *dpsi_dpsi0 = cell->dpsi_dpsi0;
    double *dtheta_dT = energy->dtheta_dT;
    double *Wpwp_node = soil_con->Wpwp_node;
    double *Wsat_node = soil_con->Wsat_node;
    double *dwat_dpsi0 = cell->dwat_dpsi0;
    double *total_matric = cell->total_matric;
    double *expt_node = soil_con->expt_node;
    double *mpar_node = soil_con->mpar_node;
    double *alpha_node = soil_con->alpha_node;
    // compute the liquid matric potential and derivatives.
    for (i = 0; i < Nsoil; i++) {
        nidx = Nsnow + i;
        if (ice[i] > 1.0e-12 && total_matric[i] < 0.0) {
            double dpsi_deffSat = 0.0;
            double xnumer = liq[i] - Wpwp_node[i];
            double ydenom = Wsat_node[i] - ice[i] - Wpwp_node[i];
            double effSat = max(xnumer / ydenom, MIN_SOILMOIST);

            // compute matric head [m]
            if (effSat < 1.0 && effSat > 0.0) {
                matric[i] = -1.0 / alpha_node[i] * pow(pow(effSat, -1.0 / mpar_node[i]) - 1.0,
                             1.0 / expt_node[i]);
            }
            else {
                matric[i] = 0.0;
            }
            
            // compute the derivative of the soil water characteristic [m]
            if (effSat < Wsat_node[i]) {
                double y1 = max(pow(effSat, -1.0 / mpar_node[i]) - 1.0, param.TOL_A);
                double d1 = (-1.0 / mpar_node[i]) * pow(effSat, -1.0 / mpar_node[i] - 1.0) / 
                            (Wsat_node[i] - Wpwp_node[i]);
                double d2 = (1.0 / expt_node[i]) * pow(y1, 1.0 / expt_node[i] - 1.0);
                dpsi_deffSat = -d1 * d2 / alpha_node[i];
            }
            dpsi_dpsi0[i] = dwat_dpsi0[i] * dpsi_deffSat * xnumer / (ydenom * ydenom);
            double deffsat_dT = -dtheta_dT[nidx] * xnumer / (ydenom * ydenom) + dtheta_dT[nidx] / ydenom;
            dpsi_dT[i] = dpsi_deffSat * deffsat_dT;
        }
        else {
            matric[i] = total_matric[i];
            dpsi_dpsi0[i] = 1.0;
            dpsi_dT[i] = 0.0;
        }
    }

    return (0);
}