/******************************************************************************
* @section DESCRIPTION
*
* This function populates the model state.
*
* If a state file is provided to the model then its contents are checked
* to see if it agrees with the current simulation set-up, if so it is used
* to initialize the model state.  If no state file is provided then the
* model initializes all variables with defaults and the user should expect
* to throw out the beginning of the simulation period as model spin-up.
******************************************************************************/

#include "vic_driver_image.h"

/******************************************************************************
* @brief    This function handles tasks related to populating model state.
******************************************************************************/
void
vic_populate_model_state(all_vars_struct *all_vars,
                         soil_con_struct *soil_con,
                         veg_con_struct **veg_con,
                         veg_lib_struct  *veg_lib,
                         rout_struct     *rout)
{
    extern domain_struct local_domain;
    extern option_struct options;

    size_t i;

    // read the model state from the netcdf file if there is one
    if (options.INIT_STATE) {
        vic_restore(all_vars, soil_con, rout);
    }
    else {
        // else generate a default state
        for (i = 0; i < local_domain.ncells_active; i++) {
            generate_default_state(&(all_vars[i]), &(soil_con[i]),
                                    veg_con[i], veg_lib);
        }
    }

    // compute those state variables that are derived from the others
    for (i = 0; i < local_domain.ncells_active; i++) {
        compute_derived_state_vars(&(all_vars[i]), &(soil_con[i]), veg_con[i]);
    }
}
