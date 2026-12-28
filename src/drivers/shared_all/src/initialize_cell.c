/******************************************************************************
 * @section DESCRIPTION
 *
 * This routine initializes the soil variable arrays for each new grid cell.
 *****************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
 * @brief    This routine initializes the soil variable arrays for each new
 *           grid cell.
 *****************************************************************************/
void
initialize_cell(cell_data_struct *cell,
                size_t            veg_num)
{
    size_t i, veg, idx;

    for (veg = 0; veg <= veg_num; veg++) {
        // Prognostic states
        for (i = 0; i < 3; i++) {
            cell[veg].Ra_over[i] = 0.0;
            cell[veg].Ra_sub[i] = 0.0;
            cell[veg].Ra_grnd[i] = 0.0;
        }
        cell[veg].IS_GLAC = false;
        cell[veg].IS_VEG = false;
        cell[veg].IS_WET = false;
        cell[veg].IS_URBAN = false;
        cell[veg].Nsoil = 0;
        cell[veg].Nnode = 0;
        cell[veg].Nroot = 0;
        cell[veg].Ra_evap = 0.0;
        cell[veg].Ra_leaf = 0.0;
        cell[veg].Ra_stem = 0.0;
        cell[veg].Qair_grnd = 0.0;
        cell[veg].Qair_soil = 0.0;
        cell[veg].Qair_snow = 0.0;
        cell[veg].QsdT_grnd = 0.0;
        cell[veg].QsdT_soil = 0.0;
        cell[veg].QsdT_snow = 0.0;
        for (i = 0; i < 3; i++) {
            cell[veg].Z0m_grnd[i] = 0.0;
            cell[veg].Z0m_sub[i] = 0.0;
            cell[veg].ref_height[i] = 0.0;
        }        
        for (i = 0; i < 2; i++) {
            cell[veg].displacement[i] = 0.0;
        } 
        cell[veg].asat = 0.0;
        cell[veg].infil_area = 0.0;
        cell[veg].zwt = 0.0;  // initial water table depth (m)
        cell[veg].max_daylen = 0.0;
        cell[veg].h2osfc = 0.0;
        cell[veg].h2osfc_ice = 0.0;
        cell[veg].h2osfc_liq = 0.0;
        cell[veg].h2osfc_T = 0.0;
        cell[veg].frac_h2o = 0.0;
        for (idx = 0; idx < MAX_SOILS; idx++) {
            cell[veg].ice[idx] = 0.0;
            cell[veg].liq[idx] = 0.0;
            cell[veg].last_ice[idx] = 0.0;
            cell[veg].last_liq[idx] = 0.0;
            cell[veg].moist[idx] = 0.0;
            cell[veg].last_moist[idx] = 0.0;
            cell[veg].soil_porosity[idx] = 0.0;
            cell[veg].lateral_flow[idx] = 0.0;
            cell[veg].excess_ice[idx] = 0.0;
            cell[veg].soil_T[idx] = 0.0;
            cell[veg].matric[idx] = 0.0;
            cell[veg].total_matric[idx] = 0.0;
            cell[veg].last_totmatric[idx] = 0.0;
            cell[veg].soil_imped[idx] = 0.0;
            cell[veg].transp_sink[idx] = 0.0;
            cell[veg].root[idx] = 0.0;
            cell[veg].hksr_int[idx] = 0.0;
            cell[veg].dconduct_dpsi[idx] = 0.0;
            cell[veg].dtransp_dpsi[idx] = 0.0;
            cell[veg].dtransp_dT[idx] = 0.0;
            cell[veg].dLiqpsi_dT[idx] = 0.0;
            cell[veg].dpsi_dpsi0[idx] = 0.0;
            cell[veg].compress[idx] = 0.0;
            cell[veg].dcompress_dpsi[idx] = 0.0;
            cell[veg].dwat_dpsi0[idx] = 0.0;
            cell[veg].dCs_dpsi0[idx] = 0.0;
            cell[veg].dCm_dpsi0[idx] = 0.0;
            cell[veg].dtheta_dpsi[idx] = 0.0;
            cell[veg].dbaseflow_dT[idx] = 0.0;
            cell[veg].dbaseflow_dpsi[idx] = 0.0;
        }
        cell[veg].rootmoist = 0.0;
        // Fluxes
        cell[veg].baseflow = 0.0;
        cell[veg].runoff = 0.0;
        cell[veg].runoff_sat = 0.0;
        cell[veg].runoff_infil = 0.0;
        cell[veg].infiltration = 0.0;
        cell[veg].soil_inflow = 0.0;
        cell[veg].recharge = 0.0;
        cell[veg].drecharge_dT = 0.0;
        cell[veg].drecharge_dpsi = 0.0;
        cell[veg].storage_aqf = 5.0; // m
        cell[veg].evap = 0.0;
        cell[veg].esoil = 0.0;
        cell[veg].Nthaw = 0;
        cell[veg].Nfrost = 0;
        cell[veg].fdepth = 0.0;
        cell[veg].tdepth = 0.0;
        cell[veg].soil_evap = 0.0;
        cell[veg].soil_dew = 0.0;
        cell[veg].soil_frost = 0.0;
        cell[veg].soil_sublim = 0.0;
        cell[veg].soil_excess = 0.0;
        cell[veg].transp_fact = 0.0;
        cell[veg].root_depth = 0.0;
        // Canopy terms
        cell[veg].transp = 0.0;
        cell[veg].canopyevap = 0.0;
        cell[veg].canopydew = 0.0;
        cell[veg].canopyfrost = 0.0;
        cell[veg].canopy_sublim = 0.0;
        cell[veg].canopy_vapor = 0.0;
    }
}
