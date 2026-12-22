/******************************************************************************
 * @section DESCRIPTION
 *
 * This routine update the nodes properties in the vertical direction.
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    This routine update the nodes properties in the vertical direction.
 *****************************************************************************/
void
update_nodes(double             pressure,
             energy_bal_struct *energy,
             cell_data_struct  *cell,
             snow_data_struct  *snow,
             soil_con_struct   *soil_con)
{
    extern parameters_struct param;
    // initialize variables
    size_t i, nidx;
    size_t Nsnow = snow->Nsnow;
    size_t old_Nnode = cell->Nnode;
    size_t tmp_Nsnow = snow->Nsnow;
    size_t tmp_Nnode = cell->Nsoil; // Nnode先设为土层节点数，根据雪层和表层数量进行增加
    size_t last_Nsnow = snow->last_Nsnow;
    double coverage = snow->coverage;
    double *T = energy->T;
    double *moist = cell->moist;
    double *density = snow->density;
    double *last_T = energy->last_T;
    double *soil_T = cell->soil_T;
    double *pack_T = snow->pack_T;
    double *dz_snow = snow->dz_snow; 
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;
    double *snow_porosity = snow->snow_porosity;
    double *snow_frac = snow->snow_frac;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *theta_moist = snow->theta_moist;
    double *last_thtmoist = snow->last_thtmoist;
    double *total_matric = cell->total_matric;
    double *last_snowfrac = snow->last_snowfrac;
    double *last_thtice = snow->last_thtice;
    double *last_thtliq = snow->last_thtliq;
    double *enthalpy = energy->enthalpy;
    double *zc_snow = snow->zc_snow;
    double *zc_soil = soil_con->zc_soil;
    double *Zsum_soil = soil_con->Zsum_soil;
    double *dtheta_dT = energy->dtheta_dT;
    double *Zsum_snow = snow->Zsum_snow;
    double *dFracLiq_dT = energy->dFracLiq_dT;
    double *last_enthalpy = energy->last_enthalpy;

    // update the number of nodes
    if (cell->h2osfc > param.TOL_A) {
        tmp_Nnode++;
        tmp_Nsnow++;
    }
    if (Nsnow > 0) {
        tmp_Nnode += Nsnow;
    }
    // update snow layer properties
    cell->Nnode = tmp_Nnode;

    // 更新节点深度信息
    double zsum = 0.0;
    for (i = 0; i < snow->Nsnow; i++) {
        zc_snow[i] = zsum + dz_snow[i] / 2.0;
        zsum += dz_snow[i];
        Zsum_snow[i] = zsum;
    }
    // 确定雪层下一层层厚度
    if (cell->IS_VEG) {
        zc_snow[Nsnow] = zc_soil[0] + Zsum_snow[Nsnow-1];
        Zsum_snow[Nsnow] = Zsum_soil[0] + Zsum_snow[Nsnow-1];
    }
    else if (cell->IS_GLAC) {
        zc_snow[Nsnow] = cell->h2osfc * 0.5 + Zsum_snow[Nsnow-1];
        Zsum_snow[Nsnow] = cell->h2osfc + Zsum_snow[Nsnow-1];
    }

    // 更新雪层性质
    for (i = 0; i < Nsnow; i++) {
        theta_ice[i] = min(1.0, pack_ice[i] / (dz_snow[i] * coverage * CONST_RHOICE));
        snow_porosity[i] = 1.0 - theta_ice[i];
        theta_liq[i] = min(snow_porosity[i], pack_liq[i] / (dz_snow[i] * coverage * CONST_RHOFW));
        theta_moist[i] = theta_ice[i] + theta_liq[i];
        double SnowMass = pack_ice[i] + pack_liq[i];
        snow_frac[i] = pack_ice[i] / SnowMass;
        density[i] = SnowMass / (dz_snow[i] * coverage);
        // 更新雪层van Genuchten水力参数
        SetVGParamsSnow(i, snow);
    }

    // update new snow layer properties
    if (Nsnow != last_Nsnow) {
        for (i = 0; i < cell->Nnode; i++) {
            if (i < Nsnow) {
                T[i] = pack_T[i];
                if (pack_T[i] < CONST_TKFRZ) {
                    dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, pack_T[i], 0.0);
                    dtheta_dT[i] = dFracLiq_dT[i] * theta_moist[i];             
                }
                else {
                    dtheta_dT[i] = 0.0;
                    dFracLiq_dT[i] = 0.0;
                }
            }
            else if (i == Nsnow && cell->h2osfc > param.TOL_A) {
                last_Nsnow++;
                T[i] = cell->h2osfc_T;
                if (cell->h2osfc_T < CONST_TKFRZ) {
                    dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, cell->h2osfc_T, 0.0);
                    dtheta_dT[i] = dFracLiq_dT[i] * theta_moist[i];             
                }
                else {
                    dtheta_dT[i] = 0.0;
                    dFracLiq_dT[i] = 0.0;
                }
            }
            else {
                nidx = i - tmp_Nsnow;
                T[i] = soil_T[nidx];
                double tmp_tkfrz = calc_tkfrz(total_matric[nidx], NULL);
                if (soil_T[nidx] < tmp_tkfrz) {
                    dtheta_dT[i] = SoilWaterRetentionCurve(DW_DT_FLAG, nidx, 0.0,
                                                           0.0, soil_T[nidx], soil_con);
                    dFracLiq_dT[i] = dtheta_dT[i] / moist[nidx];
                }
                else {
                    dtheta_dT[i] = 0.0;
                    dFracLiq_dT[i] = 0.0;
                }
            }
        }

        // update the Cs_node for the new snow layer
        prepare_full_energy(pressure,
                            cell, energy,
                            snow, soil_con);
    }

    // update the last time step values
    update_last_state(energy, cell, snow);

    // snow layer reduced
    if (last_Nsnow > Nsnow) {
        /* remove old snow layers */
        for(i = Nsnow; i < last_Nsnow; i++) {
            dz_snow[i] = 0.0;
            last_snowfrac[i] = 0.0;
            density[i] = 0.0;
            snow_porosity[i] = 0.0;
            theta_ice[i] = 0.0;
            theta_liq[i] = 0.0;
            pack_ice[i] = 0.0;
            pack_liq[i] = 0.0;
            pack_T[i] = 0.0;
            snow_frac[i] = 0.0;
            last_thtice[i] = 0.0;
            last_thtliq[i] = 0.0;
            theta_moist[i] = 0.0;
            last_thtmoist[i] = 0.0;
            snow->zc_snow[i] = 0.0;
            snow->Zsum_snow[i] = 0.0;
            snow->radius[i] = 0.0;
            snow->pack_frze[i] = 0.0;
            snow->pack_melt[i] = 0.0;
            snow->pack_outflow[i] = 0.0;
            snow->VG_airin[i] = 0.0;
            snow->VG_alpha[i] = 0.0;
            snow->VG_expt[i] = 0.0;
            snow->VG_mpar[i] = 0.0;
            snow->VG_satcut[i] = 0.0;
            snow->matric_snow[i] = 0.0;
            snow->dconduct_dwat[i] = 0.0;
            snow->dtheta_dwat[i] = 0.0;
            snow->Ksat_snow[i] = 0.0;
            snow->Wsat_snow[i] = 0.0;
            snow->Wsat_snow[i] = 0.0;
            snow->SnowLiq_deriv[i] = 0.0;
        }

        /* remove old energy layers */
        for (i = tmp_Nnode; i < old_Nnode; i++) {
            T[i] = 0.0;
            last_T[i] = 0.0;
            enthalpy[i] = 0.0;
            dtheta_dT[i] = 0.0;
            dFracLiq_dT[i] = 0.0;
            last_enthalpy[i] = 0.0;
            energy->liquid_flux[i] = 0.0;
            energy->vapor_flux[i] = 0.0;
            energy->kappa_int[i-1] = 0.0;
            energy->kappa_node[i] = 0.0;
            energy->Cs_node[i] = 0.0;
            energy->Cm_node[i] = 0.0;
            energy->dEdW_left[i] = 0.0;
            energy->dEdW_right[i] = 0.0;
            energy->dEdT_left[i] = 0.0;
            energy->dEdT_right[i] = 0.0;
            energy->dtheta_dT[i] = 0.0;
            energy->dCs_dT[i] = 0.0;
            energy->dCm_dT[i] = 0.0;
            energy->dCs_dtheta[i] = 0.0;
            energy->dFracLiq_dT[i] = 0.0;
            energy->dkappa_dT[i] = 0.0;
            energy->dkappa_dwat[i] = 0.0;
        }
    }
}