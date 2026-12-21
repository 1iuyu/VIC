/******************************************************************************
 * @section DESCRIPTION
 *
 * This subroutine computes the water sink due to plant transpiration. 
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief  
 * Compute the water sink due to plant transpiration and derivatives. 
 *****************************************************************************/
int
calc_transp_sink(cell_data_struct *cell,
                 soil_con_struct  *soil_con,
                 veg_var_struct   *veg_var)
{
    double grav2 = 0.0;
    double *transp_sink = cell->transp_sink;
    double *hksr_int = cell->hksr_int;
    double *mat_VEG = veg_var->mat_VEG;
    double *zc_soil = soil_con->zc_soil;
    double *matric = cell->matric;
    double *dpsi_dpsi0 = cell->dpsi_dpsi0;
    double *dLiqpsi_dT = cell->dLiqpsi_dT;
    double *dtransp_dpsi = cell->dtransp_dpsi;
    double *dtransp_dT = cell->dtransp_dT;

    // hydraulic redistribution duo to plant transpiration
    for (size_t i = 0; i < cell->Nroot; i++) {
        grav2 = zc_soil[i];
        transp_sink[i] = hksr_int[i] * (matric[i] - mat_VEG[3] - grav2);
        dtransp_dpsi[i] = hksr_int[i] * dpsi_dpsi0[i];
        dtransp_dT[i] = hksr_int[i] * dLiqpsi_dT[i];
    }
    
    return (0);
}