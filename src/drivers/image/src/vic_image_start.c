/******************************************************************************
* @section DESCRIPTION
*
* This routine handles the startup tasks for the image driver.
******************************************************************************/

#include "vic_driver_image.h"

/******************************************************************************
* @section PRIVATE_FUNCTION.
*
* Internal helper functions.
******************************************************************************/

static void initialize_domain_info(domain_info_struct *info);
static void initialize_global_structures(void);

/******************************************************************************
* @section PUBLICLY_FUNCTION.
*
* Wrapper function for VIC startup tasks.
******************************************************************************/
void
vic_image_start(void)
{
    extern filep_struct     filep;
    extern filenames_struct filenames;
    extern int              mpi_rank;

    // Initialize structures
    initialize_global_structures();

    if (mpi_rank == VIC_MPI_ROOT) {
        // Read the global parameter file
        filep.globalparam = open_file(filenames.global, "r");
        get_global_param(filep.globalparam);
        
    }

    // initialize image mode structures and settings
    vic_start();

}

/******************************************************************************
* @brief    Initialize domain info stucture
******************************************************************************/
static void
initialize_domain_info(domain_info_struct *info)
{
    strcpy(info->lat_var, "MISSING");
    strcpy(info->lon_var, "MISSING");
    strcpy(info->mask_var, "MISSING");
    strcpy(info->area_var, "MISSING");
    strcpy(info->frac_var, "MISSING");
    strcpy(info->y_dim, "MISSING");
    strcpy(info->x_dim, "MISSING");
    info->n_coord_dims = 0;
}

/******************************************************************************
* @brief    Initialize global structures
******************************************************************************/
static void
initialize_global_structures(void)
{
    extern domain_struct global_domain;
    extern domain_struct local_domain;
    extern int           mpi_rank;

    initialize_domain_info(&local_domain.info);
    if (mpi_rank == VIC_MPI_ROOT) {
        initialize_options();
        initialize_global();
        initialize_parameters();
        initialize_filenames();
        initialize_domain_info(&global_domain.info);
        initialize_domain(&global_domain);
    }
}