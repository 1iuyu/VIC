/******************************************************************************
 * @section DESCRIPTION
 *   
 * This routine computes phase-change heat flux for next iteration.
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    This routine computes phase-change heat flux for next iteration.
 *****************************************************************************/
void
apply_phase_change(double             iter_dt,
                   double             step_dt,
                   force_data_struct *force,
                   energy_bal_struct *energy,
                   cell_data_struct  *cell,
                   snow_data_struct  *snow,
                   veg_var_struct    *veg_var,
                   soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    // Initialize variables
    size_t i, Nsnow = snow->Nsnow;
    double phase_mass;
    double max_freeze;
    double max_melt;
    double snow_density = 0.0;
    double excess_flux = 0.0;
    double coverage = snow->coverage;
    double pressure = force->pressure;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;
    double *dz_snow = snow->dz_snow;
    double *T = energy->T;
    double *pack_T = snow->pack_T;
    double *snow_porosity = snow->snow_porosity;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *pack_frze = snow->pack_frze;
    double *pack_melt = snow->pack_melt;
    double *phase_snow = snow->phase_snow;

    // 更新冠层截留量
    double ecanopy_actual = max(0.0, cell->canopyevap - cell->transp);
    veg_var->canopy_swq = max(0.0, veg_var->canopy_swq - ecanopy_actual * iter_dt);

    // obtain equilibrium state of snow in glacier region
    if (snow->swq > param.SNOW_MAX_SURFACE_SWE && Nsnow > 0) {
        snow_density = pack_ice[0] / (dz_snow[0] * coverage);
        excess_flux = snow->swq - param.SNOW_MAX_SURFACE_SWE;
        pack_ice[0] = pack_ice[0] - excess_flux;
        dz_snow[0] -= excess_flux / snow_density;
        excess_flux /= iter_dt;
    }

    // snow layer compaction, combination, and division
    if (Nsnow > 0) {
        /* snow layer combination */
        snow_compaction(iter_dt, force, snow);
        /* snow layer combination */
        snow_combination(snow);
        /* snow layer division */
        snow_division(snow);
    }

    // 计算累计厚度和中心位置
    double cum_depth = 0.0;
    for (i = 0; i < snow->Nsnow; i++) {
        cum_depth += snow->dz_snow[i];
        snow->Zsum_snow[i] = cum_depth;  // 累计厚度到该层底部
        snow->zc_snow[i] = cum_depth - snow->dz_snow[i] / 2.0;  // 中心位置
    }

    /* Update SnowDepth and snow mass for multi-layer snow */
    if (snow->Nsnow > 0) {
        snow->swq = 0.0;
        snow->snow_depth = 0.0;
        for (i = 0; i < snow->Nsnow; i++) {
            snow->swq += pack_ice[i] + pack_liq[i];
            snow->snow_depth += dz_snow[i];
        }
        snow->snowaccum = max(snow->swq, snow->snowaccum);
    }

    // update snow quantity
    if (snow->snow_depth < param.TOL_A || snow->swq < param.TOL_A) {
        snow->swq = 0.0;
        snow->snow_depth = 0.0;
    }

    snow->snowaccum += (snow->snow_frost + snow->snow_dew) * iter_dt * coverage;
    snow->snowaccum = max(snow->swq, snow->snowaccum);

    // if snow melt, calculate snow coverage
    calc_snow_coverage(0.0, 0.0, cell,
                       snow, soil_con, SNOW_MELT);

    /* accumulate glacier excessive flow [mm] */
    snow->glac_excess = excess_flux * iter_dt;

    // Update node properties
    update_nodes(pressure, 
                 energy,  cell, 
                 snow, soil_con);
    snow->last_Nsnow = snow->Nsnow;
    snow->last_swq = snow->swq;

    for (i = 0; i < snow->Nsnow; i++) {
        // Initialize phase-change fluxes for this snow layer
        if (assert_close_double(iter_dt, step_dt, 0, 1e-12)) {
            pack_frze[i] = 0.0;
            pack_melt[i] = 0.0;
        }
        /* No phase change */
        if (fabs(phase_snow[i]) <= 1.0e-12) {
            phase_snow[i] = 0.0;
            continue;
        }
        /* Convert phase-change energy to mass */
        phase_mass = fabs(phase_snow[i]) * iter_dt * coverage / CONST_LATICE;
        /* Freezing: liquid water -> ice */
        if (phase_snow[i] > 0.0) {
            max_freeze = max(0.0, pack_liq[i]);
            phase_mass = min(phase_mass, max_freeze);
            pack_liq[i] -= phase_mass;
            pack_ice[i] += phase_mass;
            pack_frze[i] += phase_mass;
        }
        else if (phase_snow[i] < 0.0) {
            max_melt = max(0.0, pack_ice[i]);
            phase_mass = min(phase_mass, max_melt);
            pack_ice[i] -= phase_mass;
            pack_liq[i] += phase_mass;
            pack_melt[i] += phase_mass;
        }

        pack_ice[i] = max(0.0, pack_ice[i]);
        pack_liq[i] = max(0.0, pack_liq[i]);

        if (dz_snow[i] > 0.0 && coverage > 0.0) {
            theta_ice[i] = pack_ice[i] / (dz_snow[i] * coverage * CONST_RHOICE);
            theta_liq[i] = pack_liq[i] / (dz_snow[i] * coverage * CONST_RHOFW);
            theta_ice[i] = min(1.0, max(0.0, theta_ice[i]));
            theta_liq[i] = max(0.0, theta_liq[i]);
            snow_porosity[i] = max(0.0, 1.0 - theta_ice[i]);
        }
        else {
            theta_ice[i] = 0.0;
            theta_liq[i] = 0.0;
            snow_porosity[i] = 0.0;
        }
        // Clear phase-change flux after applying it.
        phase_snow[i] = 0.0;

        /* Final physical temperature constraint */
        if ((pack_ice[i] > 0.0 && pack_liq[i] > 0.0)) {
            pack_T[i] = CONST_TKFRZ;
            T[i] = CONST_TKFRZ;
        }
    }
}