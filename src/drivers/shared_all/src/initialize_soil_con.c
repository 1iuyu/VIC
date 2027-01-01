/******************************************************************************
* @section DESCRIPTION
*
* This routine initializes the soil variable arrays for each new grid cell.
******************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
* @brief   This routine initializes the soil variable arrays for each new
*          grid cell.
******************************************************************************/
void
initialize_soil_con(size_t           Nband,
                    soil_con_struct *soil_con)
{
    size_t i;
    
    soil_con->gridcel = MISSING_USI;
    soil_con->grnd_temp = 0.0;
    soil_con->elevation = 0.0;
    soil_con->lat = 0.0;
    soil_con->lng = 0.0;
    soil_con->time_zone_lng = 0.0;
    soil_con->b_infilt = 0.0;
    soil_con->b_dynamic = 0.0;
    soil_con->capil_drive = 0.0;
    soil_con->cell_area = 0.0;
    soil_con->slope = 0.0;
    soil_con->topo_std = 0.0;
    soil_con->init_zwt = 0.0;
    soil_con->coszen = 0.0;
    soil_con->daylen = 0.0;

    for (i = 0; i < MAX_LAYERS; i++) {
        soil_con->depth[i] = 0.0;
    }

    for (i = 0; i < MAX_SOILS; i++) {
        soil_con->alpha_node[i] = 0.0;
        soil_con->Cs_soil[i] = 0.0;
        soil_con->expt_node[i] = 0.0;
        soil_con->mpar_node[i] = 0.0;
        soil_con->lpar_node[i] = 0.0;
        soil_con->clay_node[i] = 0.0;
        soil_con->sand_node[i] = 0.0;
        soil_con->silt_node[i] = 0.0;
        soil_con->gravel_node[i] = 0.0;
        soil_con->dz_soil[i] = 0.0;
        soil_con->Zsum_soil[i] = 0.0;
        soil_con->zc_soil[i] = 0.0;
        soil_con->organic_node[i] = 0.0;
        soil_con->bulk_dens_avg[i] = 0.0;
        soil_con->bulk_dens_node[i] = 0.0;
        soil_con->Ksat_node[i] = 0.0;
        soil_con->Kmac_node[i] = 0.0;
        soil_con->Wpwp_node[i] = 0.0;
        soil_con->Wsat_node[i] = 0.0;
        soil_con->Wmac_node[i] = 0.0;
        soil_con->wet_soilnum[i] = 0.0;
        soil_con->wet_soilden[i] = 0.0;
        soil_con->dry_soilnum[i] = 0.0;
        soil_con->dry_soilden[i] = 0.0;
        soil_con->TK_VLMT[i] = 0.0;
        soil_con->TK_Wairdry[i] = 0.0;
        soil_con->vol_clay[i] = 0.0;
        soil_con->vol_gravel[i] = 0.0;
        soil_con->vol_organic[i] = 0.0;
        soil_con->vol_sand[i] = 0.0;
        soil_con->vol_silt[i] = 0.0;
        soil_con->soil_pore[i] = 0.0;
    }

    for (i = 0; i < Nband; i++) {
        soil_con->BandElev[i] = 0.0;
        soil_con->AreaFract[i] = 1.0;
        soil_con->Pfactor[i] = 0.0;
        soil_con->Tfactor[i] = 0.0;
    }
}