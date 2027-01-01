/******************************************************************************
 * @section DESCRIPTION
 *
 * Header file for vic_driver_image routines
 *****************************************************************************/

#ifndef VIC_DRIVER_IMAGE_H
#define VIC_DRIVER_IMAGE_H

#include "vic_driver_shared_image.h"

#define VIC_DRIVER "Image"

bool check_save_state_flag(size_t, dmy_struct *dmy_offset);
void display_current_settings(int);
void get_forcing_file_info(param_set_struct *param_set, size_t file_num);
void get_global_param(FILE *);
void vic_force(atmos_data_struct *atmos, all_vars_struct *all_vars, 
               soil_con_struct *soil_con, dmy_struct *dmy, 
               veg_con_struct **veg_con, veg_hist_struct **veg_hist);
void vic_image_start(void);
void vic_populate_model_state(all_vars_struct *all_vars, soil_con_struct *soil_con,
                              veg_con_struct **veg_con, veg_lib_struct  *veg_lib,
                              rout_struct *rout);

#endif
