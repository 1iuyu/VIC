/******************************************************************************
 * @section DESCRIPTION
 *
 * Initialize parameters structure.
 *****************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
 * @brief    Initialize parameters structure.
 *****************************************************************************/
void
initialize_parameters()
{
    extern parameters_struct param;
    // Initialize temporary parameters

    // Lapse Rate
    param.LAPSE_RATE = -0.0065;

    // Precipitation Guage Height
    param.GAUGE_HEIGHT = 1.0;

    // Huge Resistance Term
    param.HUGE_RESIST = 1e20;

    // Surface Albedo Parameters
    param.ALBEDO_BARE_SOIL = 0.2;
    // Reference height
    param.REF_HEIGHT = 2.0;
    param.REF_HEIGHT_WIND = 10.0;

    // Surface Emissivities
    param.EMISS_GRND = 0.97;
    param.EMISS_VEG = 0.97;
    param.EMISS_ICE = 0.98;
    param.EMISS_SNOW = 0.95;
    param.EMISS_H2O = 0.98;

    // Vegetation Parameters
    param.VEG_LAI_WATER_FACTOR = 0.1;
    param.VEG_RATIO_DH_A = 0.68;
    param.VEG_RATIO_DH_B = 0.67;
    param.VEG_RATIO_RL_A = 0.123;
    param.VEG_RATIO_RL_B = 0.075;

    // Saturation Vapor Pressure Parameters
    param.SVP_FRZ = 6.112;  // Vapor Pressure at Freezing STD (mb)
    param.SVP_RDAIR = 0.622;

    // Photosynthesis Parameters
    param.PHOTO_LRESC3 = 0.015;
    param.PHOTO_LRESC4 = 0.025;
    param.PHOTO_OX = 0.209;
    param.PHOTO_CX = 395.0e-06;
    param.PHOTO_CK = 4.0;
    param.PHOTO_KC = 404.9e-6;
    param.PHOTO_KO = 278.4e-3;
    param.PHOTO_CP = 4.275e-5;
    param.PHOTO_EC = 79430.0;
    param.PHOTO_EO = 36380.0;
    param.PHOTO_EP = 37830.0;
    param.PHOTO_EL = 46390.0;
    param.PHOTO_FNR = 7.16;
    param.PHOTO_EV = 72000.0;
    param.PHOTO_EJ = 50000.0;
    param.PHOTO_ET = 72000.0;
    param.PHOTO_DV = 200000.0;
    param.PHOTO_DJ = 200000.0;
    param.PHOTO_DT = 200000.0;
    param.PHOTO_FTPU = 0.167;
    param.PHOTO_FKP = 20000.0;
    param.PHOTO_FNPS = 0.15;
    param.PHOTO_LMRHD = 150650.0;
    param.PHOTO_LMRSE = 490.0;
    param.PHOTO_CROOT = 20.0;
    param.PHOTO_MAXCS = 1.0e-6;
    param.PHOTO_ER = 45000.0;
    param.PHOTO_SACT = 60.0;
    param.PHOTO_MINCONDUCT = 1.0e-16;
    param.PHOTO_RSMAX = 2.0e4;
    // Surface roughness constants
    param.ROUGH3 = 70.0;
    param.ROUGH_BETA = 7.2;
    param.ROUGH_NU = 1.5e-5;
    param.SNOW_ROUGH = 0.00085;
    param.SOIL_ROUGH = 0.000775;
    param.GLAC_ROUGH = 0.002300;
    // Soil Parameters
    param.SOIL_RROOT = 0.29e-03;
    param.SOIL_RHOROOT = 0.31e06;
    param.SOIL_SPECSTORE = 1.0e-6;  // Specific storage coefficient (m-1) of soil
    param.SOIL_ICEIMPEDE = -6.0;
    // Snow Parameters
    param.SNOW_MAX_SURFACE_SWE = 5000.0;
    param.SNOW_LIQUID_RESID = 0.02;
    param.SNOW_MAX_LIQUID_FRAC = 0.75;
    param.SNOW_NEW_SNOW_DENSITY = 50.0;
    param.SNOW_NEW_SNOW_DENS_MAX = 120.0;
    param.SNOW_NEW_SNT_C1 = 67.92;
    param.SNOW_NEW_SNT_C2 = 51.25;
    param.SNOW_NEW_SNT_C3 = 2.59;
    param.SNOW_NEW_BRAS_DENOM = 100.;
    param.SNOW_PGRAD = 0.0005;
    param.SNOW_COMPACT_A = 2.5e-6;
    param.SNOW_COMPACT_B = 0.04;
    param.SNOW_COMPACT_C = 2.0;
    param.SNOW_COMPACT_DM = 100.0;
    param.SNOW_COMPACT_ETA = 1.33e+6;
    param.SNOW_RADIUS_MIN = 54.526;
    param.SNOW_RADIUS_MAX = 1500.0;
    param.SNOW_NEW_RADIUS = 204.526;
    param.SNOW_FRZ_SCALE = 0.1;
    // BATS snow aging parameters
    param.SNOW_AGE_FACT = 1.0e6;
    param.SNOW_AGE_VAPF = 5000.;
    param.SNOW_AGE_FRZF = 10.;
    param.SNOW_AGE_SOTF = 0.3;
    param.SNOW_NEW_SNOW_COVER = 1.0;
    // BATS snow albedo parameters
    param.SNOW_COSZEN_B = 2.0;
    param.SNOW_AGE_DIR_VIS = 0.4;
    param.SNOW_AGE_DIR_NIR = 0.4;
    param.SNOW_AGE_DFS_VIS = 0.2;
    param.SNOW_AGE_DFS_NIR = 0.5;
    param.SNOW_NEW_SNOW_VIS = 0.95;
    param.SNOW_NEW_SNOW_NIR = 0.65;
    param.SNOW_BETADS = 0.5;
    param.SNOW_BETAIS = 0.5;
    // SNICAR snow albedo parameters
    param.SNOW_WET_C1 = 0.0;
    param.SNOW_WET_C2 = 4.22e-13;
    param.SNOW_AGE_SCALE_F = 5.0;
    param.SNOW_REFRZF = 1500.0;
    // Solar radiation fraction
    param.RAD_DIR_F = 0.7;
    param.RAD_VIS_F = 0.5;

    // Convergence Tolerances
    param.TOL_A = 1.0e-6;
    param.TOL_B = 1.0e-8;
    param.MAX_LIMIT = 1.0e6;

    // Wetbulb Iterations
    param.TOL_WETBULB = 1.0e-5;
    param.MAX_ITER_WETBULB = 10;

    // two-stream parameter omega for snow
    param.SNOW_OMEGAS[0] = 0.8;
    param.SNOW_OMEGAS[1] = 0.4;

    // glacier parameters
    param.GLAC_ALBEDO[0] = 0.80;
    param.GLAC_ALBEDO[1] = 0.55;
    param.LAKE_ALBEDO[0] = 0.60;
    param.LAKE_ALBEDO[1] = 0.40;

    // MOST Iterations
    param.MAX_ITER_MOST = 5;
    param.MAX_ITER_OVER = 15;

}
