/******************************************************************************
* @section DESCRIPTION
*
* Run function for image mode driver.
******************************************************************************/

#include "vic_driver_shared_image.h"

/******************************************************************************
* @brief   Run VIC for one timestep and store output data
******************************************************************************/
void
vic_image_run(double         ****out_data,
              atmos_data_struct *atmos,
              all_vars_struct   *all_vars,
              dmy_struct        *dmy_current,
              soil_con_struct   *soil_con,
              veg_con_struct   **veg_con,
              veg_hist_struct  **veg_hist,
              veg_lib_struct    *veg_lib,
              rout_struct       *rout,
              rout_param_struct *rout_param,
              stream_struct     *output_streams)
{
    extern domain_struct       local_domain;
    extern option_struct       options;
    extern global_param_struct global_param;

    char                       dmy_str[MAXSTRING];
    size_t                     i;
    timer_struct               timer;

    // Print the current timestep info before running vic_run
    sprint_dmy(dmy_str, dmy_current);

    // If running with OpenMP, run this for loop using multiple threads
    #pragma omp parallel for default(shared) private(i, timer, vic_run_ref_str)
    for (i = 0; i < local_domain.ncells_active; i++) {
        // Set global reference string (for debugging inside vic_run)
        sprintf(vic_run_ref_str, "Gridcell io_idx: %zu, timestep info: %s",
                local_domain.locations[i].io_idx, dmy_str);

        update_step_vars(&(all_vars[i]), veg_con[i], veg_hist[i]);

        timer_start(&timer);
        vic_run(&(all_vars[i]), &global_param,
                &(soil_con[i]), veg_con[i], veg_lib);
        timer_stop(&timer);

        put_data(&(all_vars[i]), veg_con[i], &soil_con[i], 
                 out_data[i], &timer, &(output_streams[0]));
    }

    // run routing over the domain
    if (options.ROUT) {
        rout_run(out_data, rout, atmos, rout_param);     // Routing routine (extension)
    }
    
    for (i = 0; i < options.Noutstreams; i++) {
        agg_stream_data(&(output_streams[i]), dmy_current, veg_con, out_data);
    }
}
