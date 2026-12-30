/******************************************************************************
 * @section DESCRIPTION
 *
 * This routine initializes the model state (energy balance, water balance, and
 * snow components) to default values.
 *****************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
* @section PRIVATE_FUNCTION.
*
* Internal helper functions.
******************************************************************************/
static void init_mesh_from_thickness(snow_data_struct *snow);
static double init_snow_coverage(double snow_swq, double snow_density,
                                     double cell_area, double veg_Cv);
static void distribute_snow_state(force_data_struct *force,
                                  snow_data_struct  *snow);

/******************************************************************************
* @section PUBLICLY_FUNCTION.
*
* Initialize the model state (energy balance, water balance, and snow 
* components) to default values.
******************************************************************************/
void
generate_default_state(all_vars_struct   *all_vars,
                       soil_con_struct   *soil_con,
                       veg_con_struct    *veg_con,
                       veg_lib_struct    *veg_lib)
{
    extern parameters_struct param;
    // 初始化变量
    int         ErrorFlag;
    size_t      Nveg;
    size_t      veg;
    size_t      band;
    size_t      Nsnow;
    size_t      idx;
    size_t      i, k;
    size_t      veg_class;
    double      Canopy_Upper;
    cell_data_struct *cell;
    snow_data_struct *snow;
    veg_var_struct *veg_var;
    energy_bal_struct *energy;
    force_data_struct *force;
    cell = all_vars->cell;
    snow = all_vars->snow;
    veg_var = all_vars->veg_var;
    energy = all_vars->energy;
    force = all_vars->force;
    Nveg = veg_con[0].vegetat_type_num;
    double *zc_soil = soil_con->zc_soil;

    /************************************
      Initialize snowpack properties
    ************************************/
    for (veg = 0; veg <= Nveg; veg++) {
        if (veg_con[veg].Cv > 0) {
            snow[veg].swq = 10.0;   // [mm] or [kg/m2]
            snow[veg].snowaccum = 10.0;
            double snow_density = 200.0;   // [kg/m3]

            if (snow[veg].swq > 0.0) {
                // calculate snow coverage
                snow[veg].coverage = init_snow_coverage(snow[veg].swq, snow_density, 
                                   soil_con->cell_area, veg_con[veg].Cv);

                // 记录雪深
                snow[veg].snow_depth = snow[veg].swq / (snow[veg].coverage * snow_density);
                /* 根据雪深初始化雪层结构：层数、各层厚度、节点中心位置、累计界面深度 */
                init_mesh_from_thickness(&snow[veg]);
            }
        }
    }

    /*********************************
      Initialize Nnode parameters
    *********************************/
    size_t Nbedrock = soil_con->Nbedrock;
    size_t Nsoil = Nbedrock - 1;
    for (veg = 0; veg <= Nveg; veg++) {
        Nsnow = snow[veg].Nsnow;
        if (veg_con[veg].Cv > 0) {
            cell[veg].Nsoil = Nsoil;
            cell[veg].Nnode = Nsoil + Nsnow;
            // If surface water exists, add an additional node for the surface water layer
            if (cell[veg].h2osfc > 0.0) {
                cell[veg].Nnode += 1;
            }
        }
    }

    /*********************************
      Initialize Surface Water
    *********************************/
    for (veg = 0; veg <= Nveg; veg++) {
        if (veg_con[veg].Cv > 0) {
            if (cell[veg].IS_WET) {
                cell[veg].h2osfc = 0.0;
                cell[veg].frac_h2o = 0.0;
            }
            else if (cell[veg].IS_GLAC) {
                cell[veg].frac_h2o = veg_con[veg].Cv;
                double glac_volume = 0.0365 * pow(soil_con->cell_area * cell[veg].frac_h2o, 1.375);
                cell[veg].h2osfc = glac_volume / soil_con->cell_area * 
                                    MM_PER_M * (CONST_RHOICE / CONST_RHOFW);
            }
        }
    }

    /******************************
       Initialize soil moistures 
    ******************************/
    for (veg = 0; veg <= Nveg; veg++) {
        if (veg_con[veg].Cv > 0) {
            // Initialize water table depth
            cell[veg].zwt = soil_con->init_zwt;
                  
            /* Initialize soil moistures */
            for (idx = 0; idx < Nsoil; idx++) {
                // 温度大于0，地下水位以上设为田间持水量，地下水位以下设为饱和含水量
                if (soil_con->Zsum_soil[idx] <= cell[veg].zwt) {
                    cell[veg].moist[idx] = soil_con->Wsat_node[idx] * 0.7;
                }
                else {
                    cell[veg].moist[idx] = soil_con->Wsat_node[idx];
                }

                if (cell[veg].moist[idx] >
                    soil_con->Wsat_node[idx]) {
                    cell[veg].moist[idx] =
                            soil_con->Wsat_node[idx];
                }
            }
        }
    }

    /*********************************
       Initialize node temperatures
    *********************************/
    for (veg = 0; veg <= Nveg; veg++) {
        if (veg_con[veg].Cv > 0) {
            band = veg_con[veg].BandIndex;
            Nsnow = snow[veg].Nsnow;
            double frac = 0.0;
            double T_snow = 0.0;
            double T_soil = 0.0;
            double surf_temp = force[band].air_temp;
            double grnd_temp  = soil_con->grnd_temp;
            double z_total = snow->snow_depth + 10.0;
            // Initialize snow node temperatures
            if (Nsnow > 0) {
                for (i = 0; i < Nsnow; i++) {
                    frac = snow[veg].zc_snow[i] / z_total;
                    T_snow = surf_temp + (grnd_temp - surf_temp) * frac;
                    snow[veg].pack_T[i] = T_snow;   /* K */
                    energy[veg].T[i] = T_snow;
                    energy[veg].last_T[i] = T_snow;
                }
            }
            
            /* Initialize soil node temperatures */
            for (k = Nsnow; k < cell[veg].Nnode; k++) {
                idx = k - Nsnow;
                if (zc_soil[idx] <= 10.0) {
                    double z_from_surf = snow[veg].snow_depth + zc_soil[idx];
                    frac = z_from_surf / z_total;
                    T_soil = surf_temp + (grnd_temp - surf_temp) * frac;
                }
                else {
                    T_soil = grnd_temp + 0.05 * (zc_soil[idx] - 10.0);
                }
                energy[veg].T[k] = T_soil;
                energy[veg].last_T[k] = T_soil;
                cell[veg].soil_T[idx] = T_soil;
            }
            /* Initial estimate of temperatures */
            energy[veg].Tfoliage = surf_temp;
            energy[veg].Tstem = surf_temp;
            energy[veg].Tcanopy = surf_temp;
            energy[veg].Tgrnd = surf_temp;
            energy[veg].Tsurf = surf_temp;
        }
    }

    /******************************************
       Compute soil thermal node properties
    ******************************************/
    for (veg = 0; veg <= Nveg; veg++) {
        // Initialize soil for existing vegetation types
        if (veg_con[veg].Cv > 0) {
            // set snow layer properties
            distribute_snow_state(&force[veg], &snow[veg]);

            // set soil moisture properties for all soil thermal nodes
            ErrorFlag =
                    distribute_node_moisture_properties(
                        &cell[veg],
                        soil_con);
                        
            if (ErrorFlag == ERROR) {
                log_err("Error setting physical properties for "
                        "soil thermal nodes"); 
            }
            // initialize last step soil layer properties
            for (i = 0; i < cell[veg].Nsoil; i++) {
                cell[veg].last_ice[i] = cell[veg].ice[i];
                cell[veg].last_liq[i] = cell[veg].liq[i];
                cell[veg].last_moist[i] = cell[veg].moist[i];
                cell[veg].last_totmatric[i] = cell[veg].total_matric[i];
            }

            /* Snow thermal properties for the layer */
            for (i = 0; i < Nsnow; i++) {
                double difft = snow[veg].pack_T[i] - CONST_TKFRZ;
                double integral = 1.0 / param.SNOW_FRZ_SCALE * atan(param.SNOW_FRZ_SCALE * difft);
                energy[veg].last_enthalpy[i] = snow_enthalpy(difft, integral, snow[veg].theta_moist[i]);
            }

            /* Soil thermal properties for the layer */
            for (i = 0; i < Nsoil; i++) {
                idx = i + Nsnow;
                double soil_tkfrz = calc_tkfrz(cell[veg].total_matric[i], NULL);
                energy[veg].last_enthalpy[idx] = soil_enthalpy(i, soil_tkfrz, &cell[veg], soil_con);
            }
        }
    }

    /******************************************
     initialize vegetation potential and actual water stress
    ******************************************/
    double root_psi = 0.0;
    double total_root = 0.0;
    for (veg = 0; veg <= Nveg; veg++) {
        if (veg_con[veg].Cv > 0.0 && !cell[veg].IS_GLAC) { // 冰川不计算植被水势
            veg_class = veg_con[veg].veg_class;
            Canopy_Upper = veg_lib[veg_class].Canopy_Upper;
            
            for (i = 0; i < cell[veg].Nroot; i++) {
                root_psi += cell[veg].root[i] * (cell[veg].matric[i] - soil_con->zc_soil[i]);
                total_root += cell[veg].root[i];
            }
            if (total_root > 0.0) {
                root_psi /= total_root;  // 加权平均根区水势
            } 
            else {
                root_psi = cell[veg].matric[0] - soil_con->zc_soil[0];
            }
            veg_var[veg].mat_VEG[3] = root_psi; // 根区水势(root)
            veg_var[veg].mat_VEG[2] = root_psi - Canopy_Upper; // 木质部水势(xyl)
            veg_var[veg].mat_VEG[1] = veg_var[veg].mat_VEG[2];  /* sunlit */
            veg_var[veg].mat_VEG[0] = veg_var[veg].mat_VEG[2];  /* shaded */
        }
    }
}

/******************************************************************************
* @brief   This subroutine initialize the snow layer structure based on snow 
*          depth, thickness of each layer, center position of nodes.
******************************************************************************/
static void 
init_mesh_from_thickness(snow_data_struct *snow)
{
    // 定义局部变量指向结构体成员
    double snow_depth = snow->snow_depth;
    double *dz_snow = snow->dz_snow;
    double *Zsum_snow = snow->Zsum_snow;
    double *zc_snow = snow->zc_snow;

    // 根据雪深确定雪层数及各层厚度
    if (snow_depth < 0.025) {
        snow->Nsnow = 0;
    }
    else if (snow_depth < 0.05) {
        snow->Nsnow = 1;
        dz_snow[0] = snow_depth;
    }
    else if (snow_depth < 0.20) {
        snow->Nsnow = 2;
        dz_snow[0] = snow_depth / 2.0;
        dz_snow[1] = snow_depth / 2.0;
    }
    else if (snow_depth < 0.55) {
        snow->Nsnow = 3;
        dz_snow[0] = 0.05;
        dz_snow[1] = 0.05;
        dz_snow[2] = snow_depth - 0.10;
    }
    else if (snow_depth < 1.30) {
        snow->Nsnow = 4;
        dz_snow[0] = 0.05;
        dz_snow[1] = 0.05;
        dz_snow[2] = 0.20;
        dz_snow[3] = snow_depth - 0.30;
    }
    else {
        snow->Nsnow = 5;
        dz_snow[0] = 0.05;
        dz_snow[1] = 0.05;
        dz_snow[2] = 0.20;
        dz_snow[3] = 0.50;
        dz_snow[4] = snow_depth - 0.80;
    }
    // 更新温度廓线
    double zsum = 0.0;
    size_t i, Nsnow = snow->Nsnow;
    for (i = 0; i < Nsnow; i++) {
        zc_snow[i] = zsum + dz_snow[i] / 2.0;
        zsum += dz_snow[i];
        Zsum_snow[i] = zsum;
    }
}

/******************************************************************************
* @brief   This subroutine iteratively solve for snow coverage based on 
*          snow water equivalent, snow density, and grid scale.
******************************************************************************/
static double 
init_snow_coverage(double snow_swq,
                   double snow_density,
                   double cell_area,
                   double veg_Cv)
{
    double GridSize = sqrt(cell_area * veg_Cv);
    double gridScalePara = min((max(GridSize, 500.0) / M_PER_KM), 36.0);
    double SNOW_MeltFac = 0.9713 + tanh(0.7436 * gridScalePara);
    double SNOW_CoverFac = 0.0062 * sinh(0.0555 * gridScalePara) + 0.0555;
    double MeltFac = pow(snow_density / 100.0, SNOW_MeltFac);

    /* 迭代求解一个合理的 coverage */
    double coverage = 1.0;
    double A = snow_swq / (snow_density * SNOW_CoverFac * MeltFac);
    for (int iter = 0; iter < 10; iter++) {
        double A_over_c = A / coverage;
        double new_coverage = tanh(A_over_c);
        double sech2_val = 1.0 - new_coverage * new_coverage;  /* sech^2(x) = 1 - tanh^2(x) */

        double f  = coverage - new_coverage;
        double df = 1.0 + sech2_val * A / (coverage * coverage);

        double delta = f / df;
        coverage -= delta;
        if (fabs(delta) < 1.0e-4) {
            break;
        }
    }

    return coverage;
}

/******************************************************************************
* @brief    This subroutine update snow water and temperature for 
*           combined snowpack layer
******************************************************************************/
static void
distribute_snow_state(force_data_struct *force,
                      snow_data_struct  *snow)

{
    // 定义局部变量指向结构体成员
    double air_temp = force->air_temp;
    double swq = snow->swq;
    double coverage = snow->coverage;
    double snow_depth = snow->snow_depth;
    double *dz_snow = snow->dz_snow;
    double *pack_T = snow->pack_T;
    double *radius = snow->radius;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *snow_porosity = snow->snow_porosity;
    double *density = snow->density;
    double *snow_frac = snow->snow_frac;
    double *last_thtice = snow->last_thtice;
    double *last_thtliq = snow->last_thtliq;
    double *theta_moist = snow->theta_moist;
    double *last_snowfrac = snow->last_snowfrac;
    double *last_thtmoist = snow->last_thtmoist;

    size_t i, Nsnow = snow->Nsnow;
    for (i = 0; i < snow->Nsnow; i++) {
        double snow_mass = swq * (dz_snow[i] / snow_depth);
        double frac_liq = SnowFreezingCurve(SNOWLIQ_FLAG, pack_T[i], 0.0);
        pack_liq[i] = frac_liq * snow_mass;
        pack_ice[i] = snow_mass - pack_liq[i];
    }

    // 更新诊断量
    for (i = 0; i < Nsnow; i++) {
        double SnowMass = pack_ice[i] + pack_liq[i];
        snow_frac[i] = pack_ice[i] / SnowMass;
        theta_ice[i] = min(1.0, pack_ice[i] / 
                        (dz_snow[i] * coverage * CONST_RHOICE));
        snow_porosity[i] = 1.0 - theta_ice[i];
        // 积雪覆盖区域内的体积分数
        theta_liq[i] = max(0.0, min(snow_porosity[i], pack_liq[i] / 
                        (dz_snow[i] * coverage * CONST_RHOFW)));
        theta_moist[i] = theta_liq[i] + theta_ice[i] *
                            (CONST_RHOICE / CONST_RHOFW);
        density[i] = SnowMass / (dz_snow[i] * coverage);
        radius[i] = new_snow_radius(air_temp); // 假设为新雪半径
    }

    // 记录历史量，供第一步时间推进用
    snow->last_Nsnow = snow->Nsnow;
    snow->last_swq = snow->swq;
    for (i = 0; i < Nsnow; i++) {
        last_thtice[i] = theta_ice[i];
        last_thtliq[i] = theta_liq[i];
        last_snowfrac[i] = snow_frac[i];
        last_thtmoist[i] = theta_moist[i];
    }
}