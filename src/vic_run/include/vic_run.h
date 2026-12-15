/******************************************************************************
 * @section DESCRIPTION #include <vic_def.h>
 *
 * Header file for vic_run routines
 *****************************************************************************/

#ifndef VIC_RUN_H
#define VIC_RUN_H

#include "vic_def.h"

void ActiveLayer(cell_data_struct *, soil_con_struct *);
void AdvectedEnergy(force_data_struct *, energy_bal_struct *, 
                    cell_data_struct *, veg_var_struct *);
bool assert_close_double(double x, double y, double rtol, double abs_tol);
bool assert_close_float(float x, float y, float rtol, float abs_tol);
void apply_phase_change(double, double, force_data_struct *, energy_bal_struct *, 
                        cell_data_struct *, snow_data_struct *, veg_var_struct *, soil_con_struct *);
void brent_PHS(size_t, double, double, double, double, double, double, double, double, 
               double, double *, double, double, double, double, double, double,
               double, double, double, double, double, double, double, double, double,
               double, double, double, double, double, double, double, double, double,
               double *, double *, double *, double *, double *, double *,
               cell_data_struct *, soil_con_struct *, veg_var_struct *, veg_lib_struct *);
int calc_stress(double *, double *, double *, double, double, double, double,
                double, double, double, double, cell_data_struct *, 
                soil_con_struct *, veg_var_struct *, veg_lib_struct *);
int calc_Jacob_mat(double, double *, energy_bal_struct *, 
                    cell_data_struct *, snow_data_struct *, soil_con_struct *);
int calc_resid_vec(double, double *, energy_bal_struct *, 
                   cell_data_struct *, snow_data_struct *, soil_con_struct *);
int CalcPhaseChange(energy_bal_struct *, cell_data_struct *, snow_data_struct *, soil_con_struct *);
void calc_rainonly(double, double, double, double, double *, double *);
double calc_veg_displacement(double, double, double);
void calc_snow_coverage(double, double, cell_data_struct *, snow_data_struct *, 
                        soil_con_struct *, int flag);
void calc_net_veg(double, double, snow_data_struct *, veg_var_struct *);
double calc_wet_bulb(double, double, double);
double calc_tkfrz(double, double *);
int calc_surf_water(double, cell_data_struct *, snow_data_struct *, soil_con_struct *);
int calc_solids_fractions(soil_con_struct *);
void calc_infil_runoff(double, double, double, double, double, double, double, double *, double *);
void calc_sat_runoff(double, double, double, double, double *, double *);
int calc_surf_humidity(double, double, double, snow_data_struct *, cell_data_struct *);
int calc_biomass_heat(double *, double *, double *, double *, double *, double *,
                      double *, veg_var_struct *, veg_lib_struct *);
int calc_dynamicVIC(double, double, double, double, double, double, cell_data_struct *, soil_con_struct *);
int calc_vapor_flux(double, energy_bal_struct *, cell_data_struct *, snow_data_struct *, soil_con_struct *);
void canopy_two_stream(double, energy_bal_struct *, veg_var_struct *, veg_lib_struct *);
int calc_transp_sink(cell_data_struct *, soil_con_struct *, veg_var_struct *);
int compute_coszen(double, double, double, unsigned short int, unsigned int, double *, double *);
void compute_soil_resis(double, cell_data_struct *, soil_con_struct *);
void calc_gradient(double *mat_LHS, const double *mat_RHS, double *grad, size_t Nstate);
void correct_precip(double *, double, double, double, double);
void ci_func_PHS(bool, size_t, double, double, double *, double *, double *, double *,
                 double *, double *, double *, double, double, double, double,
                 double, double, double, double, double, double, double, double,
                 double, double, double, double, double, double, double,
                 double, double, double, double, double, double, double,
                 cell_data_struct *, soil_con_struct *, veg_var_struct *, veg_lib_struct *);
int cheak_err(energy_bal_struct *, cell_data_struct *, snow_data_struct *, 
              soil_con_struct *, veg_var_struct *);
int distribute_node_moisture_properties(energy_bal_struct *, cell_data_struct *, 
                                        snow_data_struct *, soil_con_struct *);
void distribute_snow_state(double, force_data_struct *, snow_data_struct *);
double devries_weight(double, double, double);
double devries_weight_dga(double, double, double);
double d1plc(double, double, double);
int FrictionVelocity(double, double, double *, double *, double *, double *,
                      double *, double);
double frozen_soil(size_t, double, double, double *, soil_con_struct *);
int func_canopy_energy_bal(double, force_data_struct *,
                           energy_bal_struct *, cell_data_struct *, 
                           snow_data_struct *, soil_con_struct *,
                           veg_var_struct *, veg_lib_struct *);
int func_surf_energy_bal(force_data_struct *, energy_bal_struct *, 
                         cell_data_struct *, snow_data_struct *);
double ft(double, double);
double fth(double, double, double, double);
double fth25(double, double);
size_t get_band_idx(size_t, size_t);
void GroundAlbedo(double, double, energy_bal_struct *, cell_data_struct *);
void get_qflx(bool, double, double, double, double, double, double, 
              double *, double *, double *, double *, veg_var_struct *);
void getvegwp(double *, double, double *, double *, double, double, 
              double *, double, double, double, cell_data_struct *, 
              soil_con_struct *, veg_var_struct *, veg_lib_struct *);
double complex gauss_hyp(double complex a, double complex b,
                         double complex c, double complex z);
double gauss_hyp_wrapper(double a_real, double b_real,
                         double c_real, double z_real);
void hybrid_PHS(size_t, double *, double *, double *, double *, double *,
                double, double, double, double, double, double,
                double, double, double, double, double, double, double,
                double, double, double, double, double, double, double,
                double, double, double, double, double *, double *,
                cell_data_struct *, soil_con_struct *, 
                veg_var_struct *, veg_lib_struct *);
void initialize_roughness(double, double, cell_data_struct *, veg_var_struct *);
double initialize_MOST(double, double, double, double, double, double *);
double linear_interp(double, double, double, double, double);
int liquidhead(size_t, energy_bal_struct *, cell_data_struct *, soil_con_struct *);
double new_snow_density(double);
double new_snow_radius(double);
int photosynth_hydrostress(double, double, double, double, double, double, double,
                           double, double, cell_data_struct *, soil_con_struct *,
                           veg_var_struct *, veg_lib_struct *);
int physical_constraints(size_t, double, double, double, double *, double *, double *,
                         force_data_struct *, energy_bal_struct *, cell_data_struct *,
                         snow_data_struct *, soil_con_struct *, veg_var_struct *, veg_lib_struct *);
void prepare_full_energy(double, cell_data_struct *, energy_bal_struct *,
                         snow_data_struct *, soil_con_struct *);
double plc(double, double);
double piecewise_linear_interp(size_t, double *, double *, double);
int runoff(double, double, energy_bal_struct *, cell_data_struct *, soil_con_struct *);
void set_node_parameters(size_t, double *, double *, double *, double *);
void snow_albedo(double, snow_data_struct *, energy_bal_struct *);
int snow_hydrology(double, force_data_struct *, energy_bal_struct *, 
                   cell_data_struct *, snow_data_struct *, soil_con_struct *);
int snow_intercept(double, double, force_data_struct *,
                   snow_data_struct *, veg_var_struct *);
int snow_aging(double, double, double, energy_bal_struct *, cell_data_struct *, 
               snow_data_struct *, soil_con_struct *);
int snow_SNICAR(size_t, double, energy_bal_struct *, cell_data_struct *, snow_data_struct *);
void snow_combination(snow_data_struct *);
void snow_compaction(double, force_data_struct *, snow_data_struct *);
void snow_division(snow_data_struct *);
double snow_enthalpy(double, double, double);
double SnowFreezingCurve(int, double, double);
double soil_conductivity(double, double, double, double, double, double,
                         double, double, double, double, double *, double *);
int soil_conductivity_init(double, double, double, double, double, double, double,
                           double *, double *, double *, double *, double *, double *);
int soil_compress(double, double, double, double, double, double *, double *);
double soil_enthalpy(size_t, double, cell_data_struct *, soil_con_struct *);
void soil_hydraulic_conductivity(energy_bal_struct *, cell_data_struct *, snow_data_struct *,
                                 soil_con_struct *);
int surface_albedo(double, force_data_struct *, energy_bal_struct *, 
                   cell_data_struct *, snow_data_struct *, soil_con_struct *,
                   veg_var_struct *, veg_lib_struct *);
int surface_radiation(double *, double *, energy_bal_struct *, 
                      cell_data_struct *, snow_data_struct *, veg_var_struct *);
int surface_emissivity(energy_bal_struct *, cell_data_struct *, snow_data_struct *,
                        veg_var_struct *);
int surface_fluxes(double, force_data_struct *, 
                   energy_bal_struct *, cell_data_struct *, snow_data_struct *, 
                   soil_con_struct *, veg_var_struct *, veg_lib_struct *);                     
void svp_flags(double, double, double *, double *, double *, double *, int);
double SoilWaterRetentionCurve(int, size_t, double, double, double, soil_con_struct *);
double sign(double a, double b);
double StabilityFunc1(double);
double StabilityFunc2(double);
void spacF(double *, double *, double *, double, double, cell_data_struct *, 
           soil_con_struct *, veg_var_struct *, veg_lib_struct *);
double solve_quadratic_min(double, double, double);
void solve_quadratic(double, double, double, double *, double *);
void update_snow(double, force_data_struct *, energy_bal_struct *, 
                 cell_data_struct *, snow_data_struct *, soil_con_struct *);
int update_fluxes(double, force_data_struct *, energy_bal_struct *, cell_data_struct *, 
                   snow_data_struct *, soil_con_struct *, veg_var_struct *, veg_lib_struct *);
void update_nodes(double, energy_bal_struct *, cell_data_struct *, 
                 snow_data_struct *, soil_con_struct *);
void update_snow_fluxes(double *, double *, double *, double *,
                           double, double, double, double);
void update_last_state(energy_bal_struct *, cell_data_struct *, snow_data_struct *);
int vic_run(all_vars_struct *, global_param_struct *, soil_con_struct *,
            veg_con_struct *, veg_lib_struct *);
double volumetric_heat_capacity(double, double, double, double,
                                double, double, double, double);
void wet_bulb_Qsat(double, double, double *, double *, double *, double *);
double wrap_compute_zwt(double, cell_data_struct *, soil_con_struct *);

#endif
