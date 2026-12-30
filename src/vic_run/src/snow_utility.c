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
    update_nodes(energy, cell, 
                 snow, soil_con,
                 SNOW_ACCU);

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
        enthliq = CONST_RHOFW * CONST_CPFWICE * theta_moist * integral;
        enthice = CONST_RHOFW * CONST_CPICE * theta_moist * (difft - integral);
        enthair = CONST_RHODAIR * CONST_CPDAIR *
                   (difft - theta_moist * ((CONST_RHOFW / CONST_RHOICE) *
                   (difft - integral) + integral));
    }

    enthTemp = enthliq + enthice + enthair;

    return (enthTemp);
}