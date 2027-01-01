/******************************************************************************
* @section DESCRIPTION
*
* Stand-alone image mode driver of the VIC model
******************************************************************************/

#include "vic_driver_image.h"
#include "rout.h"   // Routing routine (extension)

size_t              NF, NR;
FILE               *LOG_DEST = NULL;
char                vic_run_ref_str[MAXSTRING];
size_t              current;
size_t             *filter_active_cells = NULL;
size_t             *mpi_map_mapping_array = NULL;
all_vars_struct    *all_vars = NULL;
atmos_data_struct  *atmos = NULL;
dmy_struct         *dmy = NULL;
dmy_struct          dmy_state;
filenames_struct    filenames;
filep_struct        filep;
domain_struct       global_domain;
global_param_struct global_param;
domain_struct       local_domain;
MPI_Comm            MPI_COMM_VIC = MPI_COMM_WORLD;
MPI_Datatype        mpi_global_struct_type;
MPI_Datatype        mpi_filenames_struct_type;
MPI_Datatype        mpi_location_struct_type;
MPI_Datatype        mpi_alarm_struct_type;
MPI_Datatype        mpi_option_struct_type;
MPI_Datatype        mpi_param_struct_type;
int                *mpi_map_local_array_sizes = NULL;
int                *mpi_map_global_array_offsets = NULL;
int                 mpi_rank;
int                 mpi_size;
option_struct       options;
optical_struct      optical;
parameters_struct   param;
param_set_struct    param_set;
soil_con_struct    *soil_con = NULL;
veg_con_struct    **veg_con = NULL;
veg_hist_struct   **veg_hist = NULL;
veg_lib_struct     *veg_lib = NULL;
metadata_struct     state_metadata[N_STATE_VARS];
metadata_struct     out_metadata[N_OUTVAR_TYPES];
double          ****out_data = NULL;  // [ncells, nvars, nhru, nelem]
stream_struct      *output_streams = NULL;  // [nstreams]
nc_file_struct     *nc_hist_files = NULL;  // [nstreams]

// Routing routine (extension)
rout_struct        *rout = NULL;
rout_param_struct   rout_param;

/******************************************************************************
* @brief   Stand-alone image mode driver of the VIC model
* @details The image mode driver runs VIC for a single timestep for all grid
*          cells before moving on to the next timestep.
*
* @param argc Argument count
* @param argv Argument vector
******************************************************************************/
int
main(int    argc,
     char **argv)
{
    int          status;
    timer_struct global_timers[N_TIMERS];
    char         state_filename[MAXSTRING];

    // start vic all timer
    timer_start(&(global_timers[TIMER_VIC_ALL]));
    // start vic init timer
    timer_start(&(global_timers[TIMER_VIC_INIT]));

    // Initialize MPI - note: logging not yet initialized
    status = MPI_Init(&argc, &argv);
    if (status != MPI_SUCCESS) {
        fprintf(stderr, "MPI error in main(): %d\n", status);
        exit(EXIT_FAILURE);
    }

    // Initialize Log Destination
    initialize_log();

    // initialize mpi
    initialize_mpi();

    // process command line arguments
    if (mpi_rank == VIC_MPI_ROOT) {
        cmd_proc(argc, argv, filenames.global);
    }

    // read global parameters
    vic_image_start();

    // allocate memory
    vic_alloc(out_data, all_vars, atmos, soil_con, veg_con, veg_hist, veg_lib);

    // allocate memory for routing
    if (options.ROUT) {
        rout_alloc(&rout, &rout_param);   // Routing routine (extension)
    }

    // make_dmy()
    initialize_time();
    dmy = make_dmy(&global_param);

    // initialize model parameters from parameter files
    vic_init(all_vars, soil_con, veg_con, veg_lib);

    // initialize routing parameters from parameter files
    if (options.ROUT) {
        rout_init(rout, &rout_param);
    }

    // initialize output structures
    vic_init_output(&(dmy[0]));

    // Initialization is complete, print settings
    log_info(
        "Initialization is complete, print global param, parameters and options structures");
    print_global_param(&global_param);
    print_option(&options);

    // stop init timer
    timer_stop(&(global_timers[TIMER_VIC_INIT]));
    // start vic run timer
    timer_start(&(global_timers[TIMER_VIC_RUN]));
    
    // Initialize the flag
    bool IS_INIT = true;
    // loop over all timesteps
    for (current = 0; current < global_param.nrecs; current++) {
        // read forcing data
        timer_continue(&(global_timers[TIMER_VIC_FORCE]));
        vic_force(atmos, all_vars, soil_con, &(dmy[current]), veg_con, veg_hist);
        timer_stop(&(global_timers[TIMER_VIC_FORCE]));

        // populate model state, either using a cold start or from a restart file
        if (IS_INIT == true) {
            vic_populate_model_state(all_vars, soil_con, veg_con, veg_lib, rout);
            IS_INIT = false;
        }
        
        // run vic over the domain
        vic_image_run(out_data, atmos, all_vars, &(dmy[current]), soil_con,
                      veg_con, veg_hist, veg_lib, rout, &rout_param, output_streams);

        // Write history files
        timer_continue(&(global_timers[TIMER_VIC_WRITE]));
        vic_write_output(&(dmy[current]));
        timer_stop(&(global_timers[TIMER_VIC_WRITE]));

        // Write state file
        if (check_save_state_flag(current, &dmy_state)) {
            debug("writing state file for timestep %zu", current);
            vic_store(all_vars, &dmy_state, rout, state_filename);
            debug("finished storing state file: %s", state_filename)
        }
    }

    // stop vic run timer
    timer_stop(&(global_timers[TIMER_VIC_RUN]));
    // start vic final timer
    timer_start(&(global_timers[TIMER_VIC_FINAL]));

    // clean up
    vic_finalize();

    // finalize MPI
    status = MPI_Finalize();
    if (status != MPI_SUCCESS) {
        log_err("MPI error: %d", status);
    }

    log_info("Completed running VIC %s", VIC_DRIVER);

    // stop vic final timer
    timer_stop(&(global_timers[TIMER_VIC_FINAL]));
    // stop vic all timer
    timer_stop(&(global_timers[TIMER_VIC_ALL]));

    if (mpi_rank == VIC_MPI_ROOT) {
        // write timing info
        write_vic_timing_table(global_timers, VIC_DRIVER);
    }

    return EXIT_SUCCESS;
}
