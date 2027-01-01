/******************************************************************************
* @section DESCRIPTION
*
* This routine initializes the veg_con variable arrays for each new grid cell.
******************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
* @brief   This routine initializes the veg_con variable arrays for each new
*          grid cell.
******************************************************************************/
void
initialize_veg_con(veg_con_struct *veg_con)
{
    size_t   i;

    veg_con->Cv = 0.;
    veg_con->veg_class = NODATA_VEG; // -1 to force a crash if inappropriate
    veg_con->vegetat_type_num = 0;
    veg_con->BandIndex = 0;
    for (i = 0; i < MONTHS_PER_YEAR; i++) {
        veg_con->LAI[i] = 0.0;
        veg_con->SAI[i] = 0.0;
        veg_con->fcanopy[i] = 0.0;
    }
}