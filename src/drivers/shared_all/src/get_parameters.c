/******************************************************************************
* @section DESCRIPTION
*
* This routine reads the VIC model parameters file
******************************************************************************/

#include "vic_driver_shared_all.h"

/******************************************************************************
* @brief   Read the VIC model parameters file.
******************************************************************************/
void
get_parameters(FILE *paramfile)
{
    char                     cmdstr[MAXSTRING];
    char                     optstr[MAXSTRING];

    extern parameters_struct param;

    /** Read through parameter file to find parameters **/

    rewind(paramfile);
    fgets(cmdstr, MAXSTRING, paramfile);

    while (!feof(paramfile)) {
        if (cmdstr[0] != '#' && cmdstr[0] != '\n' && cmdstr[0] != '\0') {
            sscanf(cmdstr, "%s", optstr);

            /* Handle case of comment line in which '#' is indented */
            if (optstr[0] == '#') {
                fgets(cmdstr, MAXSTRING, paramfile);
                continue;
            }

            /*************************************
               Get Model Parameters
            *************************************/
            // Lapse Rate
            if (strcasecmp("LAPSE_RATE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.LAPSE_RATE);
            }
            // Precipitation Guage Height
            else if (strcasecmp("GAUGE_HEIGHT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.GAUGE_HEIGHT);
            }
            // Huge Resistance Term
            else if (strcasecmp("HUGE_RESIST", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.HUGE_RESIST);
            }
            // Surface Albedo Parameters
            else if (strcasecmp("ALBEDO_BARE_SOIL", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.ALBEDO_BARE_SOIL);
            }
            // Reference height
            else if (strcasecmp("REF_HEIGHT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.REF_HEIGHT);
            }
            else if (strcasecmp("REF_HEIGHT_WIND", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.REF_HEIGHT_WIND);
            }
            // Surface Emissivities
            else if (strcasecmp("EMISS_GRND", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.EMISS_GRND);
            }
            else if (strcasecmp("EMISS_ICE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.EMISS_ICE);
            }
            else if (strcasecmp("EMISS_VEG", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.EMISS_VEG);
            }
            else if (strcasecmp("EMISS_SNOW", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.EMISS_SNOW);
            }
            else if (strcasecmp("EMISS_H2O", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.EMISS_H2O);
            }
            // Vegetation Parameters
            else if (strcasecmp("VEG_LAI_WATER_FACTOR", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.VEG_LAI_WATER_FACTOR);
            }
            else if (strcasecmp("VEG_RATIO_DH_A", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.VEG_RATIO_DH_A);
            }
            else if (strcasecmp("VEG_RATIO_DH_B", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.VEG_RATIO_DH_B);
            }
            else if (strcasecmp("VEG_RATIO_RL_A", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.VEG_RATIO_RL_A);
            }
            else if (strcasecmp("VEG_RATIO_RL_B", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.VEG_RATIO_RL_B);
            }
            // // Saturation Vapor Pressure Parameters
            else if (strcasecmp("SVP_FRZ", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SVP_FRZ);
            }
            else if (strcasecmp("SVP_RDAIR", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SVP_RDAIR);
            }       
            // Photosynthesis Parameters
            else if (strcasecmp("PHOTO_LRESC3", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_LRESC3);
            }
            else if (strcasecmp("PHOTO_LRESC4", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_LRESC4);
            }
            else if (strcasecmp("PHOTO_OX", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_OX);
            }
            else if (strcasecmp("PHOTO_CX", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_CX);
            }
            else if (strcasecmp("PHOTO_CK", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_CK);
            }
            else if (strcasecmp("PHOTO_KC", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_KC);
            }
            else if (strcasecmp("PHOTO_KO", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_KO);
            }
            else if (strcasecmp("PHOTO_CP", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_CP);
            }
            else if (strcasecmp("PHOTO_EC", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_EC);
            }
            else if (strcasecmp("PHOTO_EO", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_EO);
            }
            else if (strcasecmp("PHOTO_EP", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_EP);
            }
            else if (strcasecmp("PHOTO_EL", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_EL);
            }
            else if (strcasecmp("PHOTO_FNR", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FNR);
            }
            else if (strcasecmp("PHOTO_EV", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_EV);
            }
            else if (strcasecmp("PHOTO_EJ", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_EJ);
            }
            else if (strcasecmp("PHOTO_ET", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_ET);
            }
            else if (strcasecmp("PHOTO_DV", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_DV);
            }
            else if (strcasecmp("PHOTO_DJ", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_DJ);
            }
            else if (strcasecmp("PHOTO_DT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_DT);
            }
            else if (strcasecmp("PHOTO_FTPU", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FTPU);
            }
            else if (strcasecmp("PHOTO_FKP", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FKP);
            }
            else if (strcasecmp("PHOTO_FNPS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FNPS);
            }
            else if (strcasecmp("PHOTO_LMRHD", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_LMRHD);
            }
            else if (strcasecmp("PHOTO_LMRSE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_LMRSE);
            }
            else if (strcasecmp("PHOTO_CROOT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_CROOT);
            }
            else if (strcasecmp("PHOTO_MAXCS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_MAXCS);
            }
            else if (strcasecmp("PHOTO_ER", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_ER);
            }
            else if (strcasecmp("PHOTO_SACT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_SACT);
            }
            else if (strcasecmp("PHOTO_MINCONDUCT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_MINCONDUCT);
            }
            else if (strcasecmp("PHOTO_RSMAX", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_RSMAX);
            }
            else if (strcasecmp("PHOTO_FTPU", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FTPU);
            }
            else if (strcasecmp("PHOTO_FKP", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FKP);
            }
            else if (strcasecmp("PHOTO_FNPS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_FNPS);
            }
            else if (strcasecmp("PHOTO_LMRHD", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_LMRHD);
            }
            else if (strcasecmp("PHOTO_LMRSE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_LMRSE);
            }
            else if (strcasecmp("PHOTO_CROOT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_CROOT);
            }
            else if (strcasecmp("PHOTO_MAXCS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_MAXCS);
            }
            else if (strcasecmp("PHOTO_ER", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_ER);
            }
            else if (strcasecmp("PHOTO_SACT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_SACT);
            }
            else if (strcasecmp("PHOTO_MINCONDUCT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_MINCONDUCT);
            }
            else if (strcasecmp("PHOTO_RSMAX", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.PHOTO_RSMAX);
            }
            /* Surface roughness constants */
            else if (strcasecmp("ROUGH3", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.ROUGH3);
            }
            else if (strcasecmp("ROUGH_BETA", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.ROUGH_BETA);
            }
            else if (strcasecmp("ROUGH_NU", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.ROUGH_NU);
            }
            else if (strcasecmp("SNOW_ROUGH", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_ROUGH);
            }
            else if (strcasecmp("SOIL_ROUGH", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SOIL_ROUGH);
            }
            else if (strcasecmp("GLAC_ROUGH", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.GLAC_ROUGH);
            }
            /* Soil Parameters */
            else if (strcasecmp("SOIL_RROOT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SOIL_RROOT);
            }
            else if (strcasecmp("SOIL_RHOROOT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SOIL_RHOROOT);
            }
            else if (strcasecmp("SOIL_SPECSTORE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SOIL_SPECSTORE);
            }
            else if (strcasecmp("SOIL_ICEIMPEDE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SOIL_ICEIMPEDE);
            }
            /* Snow Parameters */
            else if (strcasecmp("SNOW_MAX_SURFACE_SWE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_MAX_SURFACE_SWE);
            }
            else if (strcasecmp("SNOW_LIQUID_RESID", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_LIQUID_RESID);
            }
            else if (strcasecmp("SNOW_MAX_LIQUID_FRAC", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_MAX_LIQUID_FRAC);
            }
            else if (strcasecmp("SNOW_NEW_SNOW_DENSITY", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNOW_DENSITY);
            }
            else if (strcasecmp("SNOW_NEW_SNOW_DENS_MAX", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNOW_DENS_MAX);
            }
            else if (strcasecmp("SNOW_NEW_SNT_C1", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNT_C1);
            }
            else if (strcasecmp("SNOW_NEW_SNT_C2", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNT_C2);
            }
            else if (strcasecmp("SNOW_NEW_SNT_C3", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNT_C3);
            }
            else if (strcasecmp("SNOW_NEW_BRAS_DENOM", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_BRAS_DENOM);
            }
            else if (strcasecmp("SNOW_PGRAD", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_PGRAD);
            }
            else if (strcasecmp("SNOW_COMPACT_A", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_COMPACT_A);
            }
            else if (strcasecmp("SNOW_COMPACT_B", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_COMPACT_B);
            }
            else if (strcasecmp("SNOW_COMPACT_C", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_COMPACT_C);
            }
            else if (strcasecmp("SNOW_COMPACT_DM", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_COMPACT_DM);
            }
            else if (strcasecmp("SNOW_COMPACT_ETA", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_COMPACT_ETA);
            }
            else if (strcasecmp("SNOW_RADIUS_MIN", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_RADIUS_MIN);
            }
            else if (strcasecmp("SNOW_RADIUS_MAX", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_RADIUS_MAX);
            }
            else if (strcasecmp("SNOW_NEW_RADIUS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_RADIUS);
            }
            else if (strcasecmp("SNOW_FRZ_SCALE", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_FRZ_SCALE);
            }
            /* BATS snow aging parameters */
            else if (strcasecmp("SNOW_AGE_FACT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_FACT);
            }
            else if (strcasecmp("SNOW_AGE_VAPF", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_VAPF);
            }
            else if (strcasecmp("SNOW_AGE_FRZF", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_FRZF);
            }
            else if (strcasecmp("SNOW_AGE_SOTF", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_SOTF);
            }
            else if (strcasecmp("SNOW_NEW_SNOW_COVER", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNOW_COVER);
            }
            /* BATS snow albedo parameters */
            else if (strcasecmp("SNOW_COSZEN_B", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_COSZEN_B);
            }
            else if (strcasecmp("SNOW_AGE_DIR_VIS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_DIR_VIS);
            }
            else if (strcasecmp("SNOW_AGE_DIR_NIR", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_DIR_NIR);
            }
            else if (strcasecmp("SNOW_AGE_DFS_VIS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_DFS_VIS);
            }
            else if (strcasecmp("SNOW_AGE_DFS_NIR", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_DFS_NIR);
            }
            else if (strcasecmp("SNOW_NEW_SNOW_VIS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNOW_VIS);
            }
            else if (strcasecmp("SNOW_NEW_SNOW_NIR", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_NEW_SNOW_NIR);
            }
            else if (strcasecmp("SNOW_BETADS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_BETADS);
            }
            else if (strcasecmp("SNOW_BETAIS", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_BETAIS);
            }
            /* SNICAR snow albedo parameters */
            else if (strcasecmp("SNOW_WET_C1", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_WET_C1);
            }
            else if (strcasecmp("SNOW_WET_C2", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_WET_C2);
            }
            else if (strcasecmp("SNOW_AGE_SCALE_F", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_AGE_SCALE_F);
            }
            else if (strcasecmp("SNOW_REFRZF", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.SNOW_REFRZF);
            }
            /* Solar radiation fraction */
            else if (strcasecmp("RAD_DIR_F", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.RAD_DIR_F);
            }
            else if (strcasecmp("RAD_VIS_F", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.RAD_VIS_F);
            }
            /* Convergence Tolerances */
            else if (strcasecmp("TOL_A", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.TOL_A);
            }
            else if (strcasecmp("TOL_B", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.TOL_B);
            }
            else if (strcasecmp("MAX_LIMIT", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.MAX_LIMIT);
            }
            /* Wetbulb Iterations */
            else if (strcasecmp("TOL_WETBULB", optstr) == 0) {
                sscanf(cmdstr, "%*s %lf", &param.TOL_WETBULB);
            }
            else if (strcasecmp("MAX_ITER_WETBULB", optstr) == 0) {
                sscanf(cmdstr, "%*s %zu", &param.MAX_ITER_WETBULB);
            }
            else if (strcasecmp("MAX_ITER_MOST", optstr) == 0) {
                sscanf(cmdstr, "%*s %zu", &param.MAX_ITER_MOST);
            }
            else if (strcasecmp("MAX_ITER_OVER", optstr) == 0) {
                sscanf(cmdstr, "%*s %zu", &param.MAX_ITER_OVER);
            }
            else {
                log_warn("Unrecognized option in the parameter file:  %s "
                         "- check your spelling", optstr);
            }
        }
        fgets(cmdstr, MAXSTRING, paramfile);
    }
}

/******************************************************************************
* @brief   Validate VIC model parameter values
******************************************************************************/
void
validate_parameters()
{
    extern parameters_struct param;
    size_t i;
    // Validate Parameters
    // Lapse Rate
    if (!(param.LAPSE_RATE >= -1 && param.LAPSE_RATE <= 0)) {
        log_err("LAPSE_RATE must be defined on the interval [-1,0] (C/m)")
    }
    // Precipitation Guage Height
    if (!(param.GAUGE_HEIGHT >= 0 && param.GAUGE_HEIGHT <= 100)) {
        log_err("GAUGE_HEIGHT must be defined on the interval [0,100] (m)")
    }
    // Huge Resistance Term
    if (!(param.HUGE_RESIST >= 0.)) {
        log_err("HUGE_RESIST must be defined on the interval [0, inf) (s/m)");
    }
    // Surface Albedo Parameters
    if (!(param.ALBEDO_BARE_SOIL >= 0 && param.ALBEDO_BARE_SOIL <= 1)) {
        log_err("ALBEDO_BARE_SOIL must be defined on the interval [0,1] (-)")
    }
    // Reference height
    if (!(param.REF_HEIGHT > 0.)) {
        log_err("REF_HEIGHT must be defined on the interval (0, inf) (m)");
    }
    if (!(param.REF_HEIGHT_WIND > 0.)) {
        log_err("REF_HEIGHT_WIND must be defined on the interval (0, inf) (m)");
    }
    // Surface Emissivities
    if (!(param.EMISS_GRND >= 0 && param.EMISS_GRND <= 1)) {
        log_err("EMISS_GRND must be defined on the interval [0,1] (-)")
    }
    if (!(param.EMISS_ICE >= 0 && param.EMISS_ICE <= 1)) {
        log_err("EMISS_ICE must be defined on the interval [0,1] (-)")
    }
    if (!(param.EMISS_VEG >= 0 && param.EMISS_VEG <= 1)) {
        log_err("EMISS_VEG must be defined on the interval [0,1] (-)")
    }
    if (!(param.EMISS_SNOW >= 0 && param.EMISS_SNOW <= 1)) {
        log_err("EMISS_SNOW must be defined on the interval [0,1] (-)")
    }
    if (!(param.EMISS_H2O >= 0 && param.EMISS_H2O <= 1)) {
        log_err("EMISS_H2O must be defined on the interval [0,1] (-)")
    }
    // Vegetation Parameters
    if (!(param.VEG_LAI_WATER_FACTOR >= 0.)) {
        log_err(
            "VEG_LAI_WATER_FACTOR must be defined on the interval [0, inf) (-)");
    }
    if (!(param.VEG_RATIO_DH_A >= 0. && param.VEG_RATIO_DH_A <= 1.)) {
        log_err("VEG_RATIO_DH_A must be defined on the interval [0,1] (-)");
    }
    if (!(param.VEG_RATIO_DH_B >= 0. && param.VEG_RATIO_DH_B <= 1.)) {
        log_err("VEG_RATIO_DH_B must be defined on the interval [0,1] (-)");
    }
    if (!(param.VEG_RATIO_RL_A >= 0. && param.VEG_RATIO_RL_A <= 1.)) {
        log_err("VEG_RATIO_RL_A must be defined on the interval [0,1] (-)");
    }
    if (!(param.VEG_RATIO_RL_B >= 0. && param.VEG_RATIO_RL_B <= 1.)) {
        log_err("VEG_RATIO_RL_B must be defined on the interval [0,1] (-)");
    }
    // Saturation Vapor Pressure Parameters
    if (!(param.SVP_FRZ > 0.)) {
        log_err("SVP_FRZ must be defined on the interval (0, inf) (mb)");
    }
    if (!(param.SVP_RDAIR > 0.)) {
        log_err("SVP_RDAIR must be defined on the interval (0, inf) (-)");
    }
    // Photosynthesis Parameters
    if (!(param.PHOTO_OX >= 0.)) {
        log_err(
            "PHOTO_OX must be defined on the interval [0, inf) (mol H2O/m2s)");
    }
    if (!(param.PHOTO_LRESC3 >= 0.)) {
        log_err("PHOTO_LRESC3 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_LRESC4 >= 0.)) {
        log_err("PHOTO_LRESC4 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_CX >= 0.)) {
        log_err("PHOTO_CX must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_CK >= 0.)) {
        log_err("PHOTO_CK must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_CP >= 0.)) {
        log_err("PHOTO_CP must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_EL >= 0.)) {
        log_err("PHOTO_EL must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_FNR >= 0.)) {
        log_err("PHOTO_FNR must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_EV >= 0.)) {
        log_err("PHOTO_EV must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_EJ >= 0.)) {
        log_err("PHOTO_EJ must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_ET >= 0.)) {
        log_err("PHOTO_ET must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_DV >= 0.)) {
        log_err("PHOTO_DV must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_DJ >= 0.)) {
        log_err("PHOTO_DJ must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_DT >= 0.)) {
        log_err("PHOTO_DT must be defined on the interval [0, inf) (J/mol)");
    }
    if (!(param.PHOTO_FTPU >= 0.)) {
        log_err("PHOTO_FTPU must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_FKP >= 0.)) {
        log_err("PHOTO_FKP must be defined on the interval [0, inf) (umol/m2s)");
    }
    if (!(param.PHOTO_FNPS >= 0.)) {
        log_err("PHOTO_FNPS must be defined on the interval [0, inf) (-)");
    }
    if (!(param.PHOTO_LMRHD >= 0.)) {
        log_err("PHOTO_LMRHD must be defined on the interval [0, inf) (J/kg)");
    }
    if (!(param.PHOTO_LMRSE >= 0.)) {
        log_err("PHOTO_LMRSE must be defined on the interval [0, inf) (J/kg)");
    }
    if (!(param.PHOTO_CROOT >= 0.)) {
        log_err("PHOTO_CROOT must be defined on the interval [0, inf) (m)");
    }
    if (!(param.PHOTO_MAXCS > 0.)) {
        log_err("PHOTO_MAXCS must be defined on the interval (0, inf) (-)");
    }
    if (!(param.PHOTO_SACT >= 0.)) {
        log_err("PHOTO_SACT must be defined on the interval [0, inf) (s)");
    }
    if (!(param.PHOTO_MINCONDUCT >= 0.)) {
        log_err("PHOTO_MINCONDUCT must be defined on the interval [0, inf) (m/s)");
    }
    if (!(param.PHOTO_RSMAX > 0.)) {
        log_err("PHOTO_RSMAX must be defined on the interval (0, inf) (s/m)");
    }
    // Surface roughness constants
    if (!(param.ROUGH3 >= 0.)) {
        log_err("ROUGH3 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.ROUGH_BETA >= 0.)) {
        log_err("ROUGH_BETA must be defined on the interval [0, inf) (-)");
    }
    if (!(param.ROUGH_NU >= 0.)) {
        log_err("ROUGH_NU must be defined on the interval [0, inf) (m2/s)");
    }
    if (!(param.SNOW_ROUGH >= 0.)) {
        log_err("SNOW_ROUGH must be defined on the interval [0, inf) (m)");
    }
    if (!(param.SOIL_ROUGH >= 0.)) {
        log_err("SOIL_ROUGH must be defined on the interval [0, inf) (m)");
    }
    if (!(param.GLAC_ROUGH >= 0.)) {
        log_err("GLAC_ROUGH must be defined on the interval [0, inf) (m)");
    }
    // Soil Parameters
    if (!(param.SOIL_RROOT >= 0.)) {
        log_err("SOIL_RROOT must be defined on the interval [0, inf) (m)");
    }
    if (!(param.SOIL_RHOROOT >= 0.)) {
        log_err("SOIL_RHOROOT must be defined on the interval [0, inf) (kg/m3)");
    }
    if (!(param.SOIL_SPECSTORE >= 0.)) {
        log_err("SOIL_SPECSTORE must be defined on the interval [0, inf) (m-1)");
    }
    // SOIL_ICEIMPEDE can be negative (default -6.0), no constraints
    if (!(param.SNOW_LIQUID_RESID >= 0. && param.SNOW_LIQUID_RESID <= 1.)) {
        log_err("SNOW_LIQUID_RESID must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_MAX_LIQUID_FRAC >= 0. && param.SNOW_MAX_LIQUID_FRAC <= 1.)) {
        log_err("SNOW_MAX_LIQUID_FRAC must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_NEW_SNT_C1 >= 0.)) {
        log_err("SNOW_NEW_SNT_C1 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_NEW_SNT_C2 >= 0.)) {
        log_err("SNOW_NEW_SNT_C2 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_NEW_SNT_C3 >= 0.)) {
        log_err("SNOW_NEW_SNT_C3 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_NEW_BRAS_DENOM > 0.)) {
        log_err("SNOW_NEW_BRAS_DENOM must be defined on the interval (0, inf) (-)");
    }
    if (!(param.SNOW_PGRAD >= 0.)) {
        log_err("SNOW_PGRAD must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_COMPACT_A >= 0.)) {
        log_err("SNOW_COMPACT_A must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_COMPACT_B >= 0.)) {
        log_err("SNOW_COMPACT_B must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_COMPACT_C >= 0.)) {
        log_err("SNOW_COMPACT_C must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_COMPACT_DM >= 0.)) {
        log_err("SNOW_COMPACT_DM must be defined on the interval [0, inf) (kg/m3)");
    }
    if (!(param.SNOW_COMPACT_ETA >= 0.)) {
        log_err("SNOW_COMPACT_ETA must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_RADIUS_MIN >= 0.)) {
        log_err("SNOW_RADIUS_MIN must be defined on the interval [0, inf) (um)");
    }
    if (!(param.SNOW_RADIUS_MAX >= 0.)) {
        log_err("SNOW_RADIUS_MAX must be defined on the interval [0, inf) (um)");
    }
    if (!(param.SNOW_NEW_RADIUS >= 0.)) {
        log_err("SNOW_NEW_RADIUS must be defined on the interval [0, inf) (um)");
    }
    if (!(param.SNOW_FRZ_SCALE >= 0.)) {
        log_err("SNOW_FRZ_SCALE must be defined on the interval [0, inf) (-)");
    }
    // BATS snow aging
    if (!(param.SNOW_AGE_FACT >= 0.)) {
        log_err("SNOW_AGE_FACT must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_AGE_VAPF >= 0.)) {
        log_err("SNOW_AGE_VAPF must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_AGE_FRZF >= 0.)) {
        log_err("SNOW_AGE_FRZF must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_AGE_SOTF >= 0.)) {
        log_err("SNOW_AGE_SOTF must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_NEW_SNOW_COVER >= 0. && param.SNOW_NEW_SNOW_COVER <= 1.)) {
        log_err("SNOW_NEW_SNOW_COVER must be defined on the interval [0,1] (-)");
    }
    // BATS snow albedo
    if (!(param.SNOW_COSZEN_B >= 0.)) {
        log_err("SNOW_COSZEN_B must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_AGE_DIR_VIS >= 0. && param.SNOW_AGE_DIR_VIS <= 1.)) {
        log_err("SNOW_AGE_DIR_VIS must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_AGE_DIR_NIR >= 0. && param.SNOW_AGE_DIR_NIR <= 1.)) {
        log_err("SNOW_AGE_DIR_NIR must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_AGE_DFS_VIS >= 0. && param.SNOW_AGE_DFS_VIS <= 1.)) {
        log_err("SNOW_AGE_DFS_VIS must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_AGE_DFS_NIR >= 0. && param.SNOW_AGE_DFS_NIR <= 1.)) {
        log_err("SNOW_AGE_DFS_NIR must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_NEW_SNOW_VIS >= 0. && param.SNOW_NEW_SNOW_VIS <= 1.)) {
        log_err("SNOW_NEW_SNOW_VIS must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_NEW_SNOW_NIR >= 0. && param.SNOW_NEW_SNOW_NIR <= 1.)) {
        log_err("SNOW_NEW_SNOW_NIR must be defined on the interval [0,1] (-)");
    }
    if (!(param.SNOW_BETADS >= 0.)) {
        log_err("SNOW_BETADS must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_BETAIS >= 0.)) {
        log_err("SNOW_BETAIS must be defined on the interval [0, inf) (-)");
    }
    // SNICAR snow albedo
    if (!(param.SNOW_WET_C1 >= 0.)) {
        log_err("SNOW_WET_C1 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_WET_C2 >= 0.)) {
        log_err("SNOW_WET_C2 must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_AGE_SCALE_F >= 0.)) {
        log_err("SNOW_AGE_SCALE_F must be defined on the interval [0, inf) (-)");
    }
    if (!(param.SNOW_REFRZF >= 0.)) {
        log_err("SNOW_REFRZF must be defined on the interval [0, inf) (s)");
    }
    if (!(param.SNOW_MAX_SURFACE_SWE >= 0.)) {
        log_err(
            "SNOW_MAX_SURFACE_SWE must be defined on the interval [0, inf) (m)");
    }
    if (!(param.SNOW_NEW_SNOW_DENSITY >= 0.)) {
        log_err(
            "SNOW_NEW_SNOW_DENSITY must be defined on the interval [0, inf) (kg/m^3)");
    }
    if (!(param.SNOW_NEW_SNOW_DENS_MAX >= 0. &&
          param.SNOW_NEW_SNOW_DENS_MAX <= 700.)) {
        log_err(
            "SNOW_NEW_SNOW_DENS_MAX must be defined on the interval [0, 700) (kg/m^3)");
    }
    // Solar radiation fraction
    if (!(param.RAD_DIR_F >= 0. && param.RAD_DIR_F <= 1.)) {
        log_err("RAD_DIR_F must be defined on the interval [0,1] (-)");
    }
    if (!(param.RAD_VIS_F >= 0. && param.RAD_VIS_F <= 1.)) {
        log_err("RAD_VIS_F must be defined on the interval [0,1] (-)");
    }
    // Convergence Tolerances
    if (!(param.TOL_A > 0.)) {
        log_err("TOL_A must be defined on the interval (0, inf) (-)");
    }
    if (!(param.TOL_B > 0.)) {
        log_err("TOL_B must be defined on the interval (0, inf) (-)");
    }
    if (!(param.MAX_LIMIT > 0.)) {
        log_err("MAX_LIMIT must be defined on the interval (0, inf) (-)");
    }
    // Wetbulb Iterations
    if (!(param.TOL_WETBULB > 0.)) {
        log_err("TOL_WETBULB must be defined on the interval (0, inf) (-)");
    }
    if (!(param.MAX_ITER_WETBULB > 0)) {
        log_err("MAX_ITER_WETBULB must be defined on the interval (0, inf) (-)");
    }
    // MOST Iterations
    if (!(param.MAX_ITER_MOST > 0)) {
        log_err("MAX_ITER_MOST must be defined on the interval (0, inf) (-)");
    }
    if (!(param.MAX_ITER_OVER > 0)) {
        log_err("MAX_ITER_OVER must be defined on the interval (0, inf) (-)");
    }
    // two-stream parameter omega for snow
    for (i = 0; i < 2; i++) {
        if (!(param.SNOW_OMEGAS[i] >= 0. && param.SNOW_OMEGAS[i] <= 1.)) {
            log_err("SNOW_OMEGAS[%zu] must be defined on the interval [0,1] (-)", i);
        }
    }
    // glacier / lake albedo
    for (i = 0; i < 2; i++) {
        if (!(param.GLAC_ALBEDO[i] >= 0. && param.GLAC_ALBEDO[i] <= 1.)) {
            log_err("GLAC_ALBEDO[%zu] must be defined on the interval [0,1] (-)", i);
        }
        if (!(param.LAKE_ALBEDO[i] >= 0. && param.LAKE_ALBEDO[i] <= 1.)) {
            log_err("LAKE_ALBEDO[%zu] must be defined on the interval [0,1] (-)", i);
        }
    }
}