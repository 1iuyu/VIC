/******************************************************************************
 * @section DESCRIPTION
 *
 * This routine initializes the snow variable arrays for each new grid cell.
 *****************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
 * @brief    Initialize the snow variable arrays for each new grid cell.
 *****************************************************************************/
void
initialize_snow(snow_data_struct *snow,
                size_t            veg_num)
{
    // Local variables
    size_t idx, i;

    for (i = 0; i <= veg_num; i++) {
        // Prognostic states
        snow[i].Nsnow = 0;
        snow[i].last_Nsnow = 0;
        snow[i].coverage = 0.0;
        snow[i].snowage = 0.0;
        snow[i].last_swq = 0.0;
        snow[i].snow_depth = 0.0;
        snow[i].new_snow_density = 0.0;
        snow[i].snow_outflow = 0.0;
        for (idx = 0; idx < MAX_SNOWS; idx++) {
            snow[i].dz_snow[idx] = 0.0;
            snow[i].radius[idx] = 0.0;
            snow[i].Zsum_snow[idx] = 0.0;
            snow[i].zc_snow[idx] = 0.0;
            snow[i].pack_liq[idx] = 0.0;
            snow[i].pack_ice[idx] = 0.0;
            snow[i].theta_ice[idx] = 0.0;
            snow[i].theta_liq[idx] = 0.0;
            snow[i].pack_T[idx] = 0.0;
            snow[i].density[idx] = 0.0;
            snow[i].pack_outflow[idx] = 0.0;
            snow[i].last_thtice[idx] = 0.0;
            snow[i].last_thtliq[idx] = 0.0;
            snow[i].snow_frac[idx] = 0.0;
            snow[i].snow_porosity[idx] = 0.0;
            snow[i].pack_melt[idx] = 0.0;
            snow[i].pack_frze[idx] = 0.0;
            snow[i].last_snowfrac[idx] = 0.0;
            snow[i].theta_moist[idx] = 0.0;
            snow[i].last_thtmoist[idx] = 0.0;
            snow[i].VG_alpha[idx] = 0.0;
            snow[i].VG_expt[idx] = 0.0;
            snow[i].VG_mpar[idx] = 0.0;
            snow[i].VG_airin[idx] = 0.0;
            snow[i].VG_satcut[idx] = 0.0;
            snow[i].matric_snow[idx] = 0.0;
            snow[i].dconduct_dwat[idx] = 0.0;
            snow[i].dtheta_dwat[idx] = 0.0;
            snow[i].Ksat_snow[idx] = 0.0;
            snow[i].Wsat_snow[idx] = 0.0;
            snow[i].Wpwp_snow[idx] = 0.0;
            snow[i].dhdT_snow[idx] = 0.0;
            snow[i].dhdwat_snow[idx] = 0.0;
        }
        snow[i].glac_excess = 0.0;
        snow[i].pack_comb = 0.0;
        snow[i].snow_dew = 0.0;
        snow[i].snow_evap = 0.0;
        snow[i].snow_frost = 0.0;
        snow[i].snow_sublim = 0.0;
        snow[i].delta_depth = 0.0;
        snow[i].swq = 0.0;
        snow[i].snowaccum = 0.0;
    }
}
