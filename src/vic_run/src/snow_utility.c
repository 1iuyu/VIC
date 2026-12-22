/******************************************************************************
* @section DESCRIPTION
*
* Collection of snow utilities.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief     Estimate the density of new snow.
*
* @note     DENS_SNTHRM = Algorithm is taken from SNTHERM89, adjusted for an
*               essentially single-layer model.
*           DENS_BRAS   = Original algorithm, originally based on a plot of
*               seasonal variation of typical snow densities found in Bras
*               (figure 6.10, p 258).  Because this equation was developed by
*               regression against data from Southern Manitoba, it therefore is
*               limited in applicability to other regions.
******************************************************************************/
double
new_snow_density(double air_temp)

{
    extern parameters_struct param;
    extern option_struct     options;

    double                   density_new;

    density_new = 0.0;
    air_temp = K_TO_C(air_temp);
    
    if (options.SNOW_DENSITY == DENS_SNTHRM) {
        // new snow density based on Hedstrom and Pomeroy (1998)
        density_new = param.SNOW_NEW_SNT_C1 + param.SNOW_NEW_SNT_C2 * exp(
            air_temp / param.SNOW_NEW_SNT_C3);
    }
    else if (options.SNOW_DENSITY == DENS_BRAS) {
        // equation 6.2 in Bras 1990
        air_temp = C_TO_F(air_temp);
        if (air_temp > 0) {
            density_new = param.SNOW_NEW_SNOW_DENSITY + GRAMS_PER_KG *
                          (air_temp / param.SNOW_NEW_BRAS_DENOM) *
                          (air_temp / param.SNOW_NEW_BRAS_DENOM);
        }
        else {
            density_new = param.SNOW_NEW_SNOW_DENSITY;
        }
    }
    else {
        log_err("Unknown SNOW_DENSITY option");
    }

    // cap new snow density to prevent the calculation from
    // becoming unphysical
    if (density_new > param.SNOW_NEW_SNOW_DENS_MAX) {
        density_new = param.SNOW_NEW_SNOW_DENS_MAX;
    }

    return (density_new);
}

/******************************************************************************
* @brief    This subroutine computes the snow pack surface albedo.'
*
* @note     Computes albedo as a function of snow age and season, based on the
*           algorithm of the US Army Corps of Engineers.
******************************************************************************/
void
snow_albedo(double             coszen,
            snow_data_struct  *snow,
            energy_bal_struct *energy)
{
    extern parameters_struct param;
    extern option_struct     options;
    double solar_fact = 0.0;
    double coszen_fact = 0.0;
    double *AlbedoSnowDir = energy->AlbedoSnowDir;
    double *AlbedoSnowDfs = energy->AlbedoSnowDfs;

    double SnowAge_fact = snow->snowage / (1.0 + snow->snowage);
    /** New Snow **/
    solar_fact = param.SNOW_COSZEN_B;
    coszen_fact = (1.0 + 1.0 / solar_fact) / (1.0 + 2.0 * solar_fact * coszen) - 
                                                             (1.0 / solar_fact);
    if (coszen_fact < 0.0) {
        coszen_fact = 0.0;
    }
    AlbedoSnowDfs[0] = param.SNOW_NEW_SNOW_VIS * 
                                 (1.0 - param.SNOW_AGE_DFS_VIS * SnowAge_fact);
    AlbedoSnowDfs[1] = param.SNOW_NEW_SNOW_NIR * 
                                 (1.0 - param.SNOW_AGE_DFS_NIR * SnowAge_fact);
    AlbedoSnowDir[0] = AlbedoSnowDfs[0] + param.SNOW_AGE_DIR_VIS * 
                                        coszen_fact * (1.0 - AlbedoSnowDfs[0]);
    AlbedoSnowDir[1] = AlbedoSnowDfs[1] + param.SNOW_AGE_DIR_NIR * 
                                        coszen_fact * (1.0 - AlbedoSnowDfs[1]);

}

/******************************************************************************
* @brief    This subroutine update snow water equivalent and snow depth
*
* @note     Computes albedo as a function of snow age and season, based on the
*           algorithm of the US Army Corps of Engineers.
******************************************************************************/
void
update_snow(double             step_dt,
            force_data_struct *force,
            energy_bal_struct *energy,
            cell_data_struct  *cell,
            snow_data_struct  *snow,
            soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    /* 定义局部变量指向结构体成员 */
    double snowfall = force->snowf;
    double rainfall = force->rainf;
    double pressure = force->pressure;
    double *dz_snow = snow->dz_snow;
    double *pack_T = snow->pack_T;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;

    /* initialize */
    size_t new_layer = 0;
    double delta_depth = 0.0;
    double coverage = snow->coverage;
    double new_snow_density = snow->new_snow_density;

    /* Update snow water equivalent and snow depth */
    if (snowfall > 0.0 && coverage > 0.0 && new_snow_density > 0.0) {
        delta_depth = snowfall / (coverage * new_snow_density);
    }
    snow->delta_depth = delta_depth;

    /* shallow snow or no layer */
    if (snow->Nsnow == 0 && snowfall > 0.0) {
        snow->snow_depth += delta_depth * step_dt;
        snow->swq += snowfall * step_dt;
    }

    // 如果没有雪层，且雪深大于0.025m，则创建一个新的雪层
    if (snow->Nsnow == 0 && snow->snow_depth > 0.025 && snow->swq > 0.1) {
        snow->Nsnow = 1;
        new_layer = 1;
        dz_snow[0] = snow->snow_depth;
        pack_T[0] = min(CONST_TKTRIP, energy->Tgrnd);
        pack_ice[0] = snow->swq;
        pack_liq[0] = 0.0;
    }
    // 如果有雪层，且雪深大于0.025m，则更新现有雪层的厚度和水当量
    if (snow->Nsnow > 0 && new_layer == 0 && (snowfall > 0.0 || rainfall > 0.0)) {
        pack_ice[0] += snowfall * step_dt;
        pack_liq[0] += rainfall * step_dt;
        dz_snow[0] += delta_depth * step_dt;
    }
    // Update node properties
    if ((snow->Nsnow > 0 && snowfall > 0.0) || 
        snow->Nsnow != snow->last_Nsnow) {
        update_nodes(pressure, 
                    energy,  cell, 
                    snow, soil_con);
    }

}

/******************************************************************************
* @brief    This subroutine update snow water and temperature for 
*           combined snowpack layer
******************************************************************************/
void
comb_snow_fluxes(double    *depth1,
                 double    *liq1,
                 double    *ice1,
                 double    *temp1,
                 double     depth2,
                 double     liq2,
                 double     ice2,
                 double     temp2)
{
    // 设置临时变量
    double  enthalpy1;
    double  enthalpy2;
    double  comb_depth;
    double  comb_ice;
    double  comb_liq;
    double  comb_enthalpy;
    double  comb_temp; 

    comb_depth = (*depth1) + depth2;
    comb_ice = (*ice1) + ice2;
    comb_liq = (*liq1) + liq2;
    enthalpy1 = (CONST_CPFWICE * (*liq1) + CONST_CPICE * (*ice1)) *
                (*temp1 - CONST_TKFRZ) + *liq1 * CONST_LATICE;
    enthalpy2 = (CONST_CPFWICE * liq2 + CONST_CPICE * ice2) *
                (temp2 - CONST_TKFRZ) + liq2 * CONST_LATICE;
    comb_enthalpy = enthalpy1 + enthalpy2;
    if (comb_enthalpy < 0.) {
        comb_temp = CONST_TKFRZ + comb_enthalpy / (CONST_CPFWICE * comb_liq +
                                            CONST_CPICE * comb_ice);
    }
    else if (comb_enthalpy < comb_ice * CONST_RHOFW) {
        comb_temp = CONST_TKFRZ;
    }
    else {
        comb_temp = CONST_TKFRZ + (comb_enthalpy - comb_liq * CONST_LATICE) / 
                        (CONST_CPFWICE * comb_liq + CONST_CPICE * comb_ice);
    }
    (*depth1) = comb_depth;
    (*liq1) = comb_liq;
    (*ice1) = comb_ice;
    (*temp1) = comb_temp;

}

/******************************************************************************
* @brief    This subroutine update snow water and temperature for 
*           combined snowpack layer
******************************************************************************/
void
distribute_snow_state(double             grnd_T,
                      force_data_struct *force,
                      snow_data_struct  *snow)

{
    // 定义局部变量指向结构体成员
    double air_temp = force->air_temp;
    double swq = snow->swq;
    double coverage = snow->coverage;
    double snow_depth = snow->snow_depth;
    double *dz_snow = snow->dz_snow;
    double *Zsum_snow = snow->Zsum_snow;
    double *zc_snow = snow->zc_snow;
    double *pack_T = snow->pack_T;
    double *radius = snow->radius;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *snow_porosity = snow->snow_porosity;
    double *density = snow->density;
    double *snow_frac = snow->snow_frac;
    double *last_thtice = snow->last_thtice;
    double *last_thtliq = snow->last_thtliq;
    double *theta_moist = snow->theta_moist;
    double *last_snowfrac = snow->last_snowfrac;
    double *last_thtmoist = snow->last_thtmoist;

    // 根据雪深确定雪层数及各层厚度
    if (snow_depth < 0.025) {
        snow->Nsnow = 0;
    }
    else if (snow_depth < 0.05) {
        snow->Nsnow = 1;
        dz_snow[0] = snow_depth;
    }
    else if (snow_depth < 0.20) {
        snow->Nsnow = 2;
        dz_snow[0] = snow_depth / 2.0;
        dz_snow[1] = snow_depth / 2.0;
    }
    else if (snow_depth < 0.55) {
        snow->Nsnow = 3;
        dz_snow[0] = 0.05;
        dz_snow[1] = 0.05;
        dz_snow[2] = snow_depth - 0.10;
    }
    else if (snow_depth < 1.30) {
        snow->Nsnow = 4;
        dz_snow[0] = 0.05;
        dz_snow[1] = 0.05;
        dz_snow[2] = 0.20;
        dz_snow[3] = snow_depth - 0.30;
    }
    else {
        snow->Nsnow = 5;
        dz_snow[0] = 0.05;
        dz_snow[1] = 0.05;
        dz_snow[2] = 0.20;
        dz_snow[3] = 0.50;
        dz_snow[4] = snow_depth - 0.80;
    }
    // 更新温度廓线
    double zsum = 0.0;
    size_t i, Nsnow = snow->Nsnow;
    double T_surf = min(air_temp, CONST_TKFRZ);
    double T_bot  = min(air_temp + (grnd_T - air_temp) * 0.004, CONST_TKFRZ);
    for (i = 0; i < snow->Nsnow; i++) {
        zc_snow[i] = zsum + dz_snow[i] / 2.0;
        zsum += dz_snow[i];
        Zsum_snow[i] = zsum;
        double frac = zc_snow[i] / snow_depth;
        pack_T[i] = T_surf + frac * (T_bot - T_surf);   /* K */
        double snowlyr_mass = swq * (dz_snow[i] / snow_depth);
        double frac_liq = SnowFreezingCurve(SNOWLIQ_FLAG, pack_T[i], 0.0);
        pack_liq[i] = frac_liq * snowlyr_mass;
        pack_ice[i] = snowlyr_mass - pack_liq[i];
    }

    // 更新诊断量
    for (i = 0; i < Nsnow; i++) {
        double SnowMass = pack_ice[i] + pack_liq[i];
        snow_frac[i] = pack_ice[i] / SnowMass;
        theta_ice[i] = min(1.0, pack_ice[i] / 
                        (dz_snow[i] * coverage * CONST_RHOICE));
        snow_porosity[i] = 1.0 - theta_ice[i];
        // 积雪覆盖区域内的体积分数
        theta_liq[i] = max(0.0, min(snow_porosity[i], pack_liq[i] / 
                        (dz_snow[i] * coverage * CONST_RHOFW)));
        theta_moist[i] = theta_liq[i] + theta_ice[i] *
                            (CONST_RHOICE / CONST_RHOFW);
        density[i] = SnowMass / (dz_snow[i] * coverage);
        radius[i] = new_snow_radius(air_temp); // 假设为新雪半径
        // 计算雪层van Genuchten水力参数
        SetVGParamsSnow(i, snow);
    }

    // 记录历史量，供第一步时间推进用
    snow->last_Nsnow = snow->Nsnow;
    snow->last_swq = snow->swq;
    for (i = 0; i < Nsnow; i++) {
        last_thtice[i] = theta_ice[i];
        last_thtliq[i] = theta_liq[i];
        last_snowfrac[i] = snow_frac[i];
        last_thtmoist[i] = theta_moist[i];
    }
}

/******************************************************************************
* @brief    This subroutine computes fresh snow grain radius
*
* @note     This is implemented to remedy an outstanding bias that SNICAR has 
*           in initial grain size.
******************************************************************************/
double
new_snow_radius(double air_temp)

{
    extern parameters_struct param;
    double new_snow_radius = 0.0;
    double tmax = CONST_TKFRZ;
    double tmin = CONST_TKFRZ - 30.0;

    if (air_temp < tmin) {
        new_snow_radius = param.SNOW_RADIUS_MIN;
    }
    else if (air_temp > tmax) {
        new_snow_radius = param.SNOW_RADIUS_MAX;
    }
    else {
        new_snow_radius = (tmax - air_temp) / (tmax - tmin) * param.SNOW_RADIUS_MIN +
                            (air_temp - tmin) / (tmax - tmin) * param.SNOW_RADIUS_MAX;
    }

    return(new_snow_radius);
}

/******************************************************************************
* @brief    This subroutine computes the temperature component of snow layer
*           enthalpy (J m-3).
******************************************************************************/
double
snow_enthalpy(double  difft,
              double  integral,
              double  theta_moist)
{
    // 初始化
    double enthTemp = 0.0;
    double enthliq, enthice, enthair;

    if (difft >= 0.0) {
        enthliq = CONST_RHOFW * CONST_CPFWICE * theta_moist * difft;
        enthice = 0.0;
        enthair = CONST_RHODAIR * CONST_CPDAIR * (1.0 - theta_moist) * difft;
    }
    else {
        enthliq  = CONST_RHOFW * CONST_CPFWICE * theta_moist * integral;
        enthice  = CONST_RHOFW * CONST_CPICE * theta_moist * (difft - integral);
        enthair  = CONST_RHODAIR * CONST_CPDAIR *
                   (difft - theta_moist * ((CONST_RHOFW / CONST_RHOICE) *
                   (difft - integral) + integral));
    }

    enthTemp = enthliq + enthice + enthair;

    return (enthTemp);
}

/******************************************************************************
* @brief    This subroutine computes the van Genuchten model Parameters
*           for snow layers.
******************************************************************************/
int
SetVGParamsSnow(size_t            i,
                snow_data_struct *snow)
{
    extern parameters_struct param;
    const double TuningFactor = 0.75;  //Tuning factor for scaling
    const double MuWater = 0.001792;   // Dynamic viscosity [Pa s]
    const double MaxResidual = 0.02;   // Maximum residual water content
    const double ResidualFactor = 0.75;
    const double MinPore = 1.0e-8;
    // 初始化变量
    double *VG_alpha = snow->VG_alpha;
    double *VG_mpar = snow->VG_mpar;
    double *VG_expt = snow->VG_expt;
    double *Ksat_snow = snow->Ksat_snow;
    double *Wsat_snow = snow->Wsat_snow;
    double *Wpwp_snow = snow->Wpwp_snow;
    double *theta_liq = snow->theta_liq;
    double *theta_ice = snow->theta_ice;
    double *VG_airin = snow->VG_airin;
    double *VG_satcut = snow->VG_satcut;
    double tmp_radius = snow->radius[i] * param.TOL_A;
    // Yamaguchi et al. (2012): dry snow density [kg/m3]
    VG_alpha[i] = 4.4e6 * pow(theta_ice[i] * CONST_RHOICE /
                                (2.0 * tmp_radius), -0.98);
    // Yamaguchi et al. (2012): VG n parameter
    VG_expt[i] = 1.0 + 2.7e-3 * pow(theta_ice[i] * CONST_RHOICE /
                                (2.0 * tmp_radius), 0.61);
    // VG m parameter
    VG_mpar[i] = 1.0 - 1.0 / VG_expt[i];
    // Saturated liquid water content [m3/m3]
    Wsat_snow[i] = (1.0 - theta_ice[i]) * CONST_RHOICE / CONST_RHOFW;
    // Dynamic residual water content [m3/m3]
    Wpwp_snow[i] = min(MaxResidual, max(Wpwp_snow[i],
                                ResidualFactor * max(theta_liq[i], 0.0)));
    // Ensure residual water content is smaller than saturation
    Wpwp_snow[i] = min(Wpwp_snow[i], max(Wsat_snow[i] - MinPore, 0.0));

    // Calonne et al. (2012): saturated hydraulic conductivity [m/s]
    // 0.75 * (2 * radius)^2 = 3.0 * radius^2
    if (1.0 - theta_ice[i] > 0.25) {
        Ksat_snow[i] = CONST_RHOFW * CONST_G / MuWater *
                    TuningFactor * pow(2.0 * tmp_radius, 2.0) *
                    exp(-0.013 * theta_ice[i] * CONST_RHOICE);
    }
    else {
        // Eq. 5 in Golden, K. M., H. Eicken, A. L. Heaton, J. Miner, D. J. Pringle, and J. Zhu (2007), 
        // Thermal evolution of permeability and microstructure in sea ice, Geophys. Res. Lett., 34, L16501, 
        // doi:10.1029/2007GL030447:
        Ksat_snow[i] = 3e-8 * pow((1.0 - min(1.0, theta_ice[i])), 3.0) * (CONST_G * CONST_RHOFW) / MuWater;
    }
    // Set air entry pressure
    VG_airin[i] = AirEntryPressureHead(0.005, 273.0);

    // Calculate saturation at cut-off point h_e (see Ippisch et al (2006)).
    VG_satcut[i] = pow((1.0 + pow(VG_alpha[i] * fabs(VG_airin[i]), VG_expt[i])), -1.0 * VG_mpar[i]);

    return (0);
}