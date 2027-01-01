/******************************************************************************
* @section DESCRIPTION
*
* Finalize VIC run by freeing memory and closing open files.
******************************************************************************/

#include "vic_driver_shared_image.h"

/******************************************************************************
* @brief   Finalize VIC run by freeing memory and closing open files.
******************************************************************************/
void
vic_finalize(void)
{
    extern size_t             *filter_active_cells;
    extern size_t             *mpi_map_mapping_array;
    extern dmy_struct         *dmy;
    extern all_vars_struct    *all_vars;
    extern atmos_data_struct  *atmos;
    extern domain_struct       global_domain;
    extern domain_struct       local_domain;
    extern filep_struct        filep;
    extern int                *mpi_map_local_array_sizes;
    extern int                *mpi_map_global_array_offsets;
    extern int                 mpi_rank;
    extern nc_file_struct     *nc_hist_files;
    extern option_struct       options;
    extern double          ****out_data;
    extern stream_struct      *output_streams;
    extern soil_con_struct    *soil_con;
    extern veg_con_struct    **veg_con;
    extern veg_hist_struct   **veg_hist;
    extern veg_lib_struct     *veg_lib;
    extern MPI_Datatype        mpi_global_struct_type;
    extern MPI_Datatype        mpi_filenames_struct_type;
    extern MPI_Datatype        mpi_location_struct_type;
    extern MPI_Datatype        mpi_alarm_struct_type;
    extern MPI_Datatype        mpi_option_struct_type;
    extern MPI_Datatype        mpi_param_struct_type;
    // Routing routine (extension)
    extern rout_struct        *rout;
    extern rout_param_struct   rout_param;

    size_t                     i, j;
    int                        status;
    
    if (mpi_rank == VIC_MPI_ROOT) {
        // close the global parameter file
        fclose(filep.globalparam);

        // close the netcdf history file if it is still open
        for (i = 0; i < options.Noutstreams; i++) {
            if (nc_hist_files[i].open == true) {
                status = nc_close(nc_hist_files[i].nc_id);
                check_nc_status(status, "Error closing history file");
            }
            free(nc_hist_files[i].nc_vars);
        }
        free(nc_hist_files);
    }

    for (i = 0; i < local_domain.ncells_active; i++) {
        free_atmos(&(atmos[i]));
        free(soil_con[i].AreaFract);
        free(soil_con[i].BandElev);
        free(soil_con[i].Tfactor);
        free(soil_con[i].Pfactor);
        for (j = 0; j < local_domain.locations[i].nveg + 1; j++) {
            free_veg_hist(&(veg_hist[i][j]));
        }
        free_all_vars(&(all_vars[i]));
        free(veg_con[i]);
        free(veg_hist[i]);
    }

    free_out_data(output_streams, out_data);
    free_streams(&output_streams);
    free(dmy);
    free(atmos);
    free(soil_con);
    free(veg_con);
    free(veg_hist);
    free(veg_lib);
    free(all_vars);
    free(local_domain.locations);
    
    if (options.ROUT) {
        rout_free(rout, &rout_param);
        rout = NULL;
    }
    if (mpi_rank == VIC_MPI_ROOT) {
        free(filter_active_cells);
        free(global_domain.locations);
        free(mpi_map_local_array_sizes);
        free(mpi_map_global_array_offsets);
        free(mpi_map_mapping_array);
    }

    MPI_Type_free(&mpi_global_struct_type);
    MPI_Type_free(&mpi_filenames_struct_type);
    MPI_Type_free(&mpi_location_struct_type);
    MPI_Type_free(&mpi_alarm_struct_type);
    MPI_Type_free(&mpi_option_struct_type);
    MPI_Type_free(&mpi_param_struct_type);
    finalize_logging();
}
