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
    size_t i, nidx, oidx;
    size_t Nsnow = snow->Nsnow;
    size_t old_Nnode = cell->Nnode;
    size_t tmp_Nsnow = snow->Nsnow;
    size_t Nsoil = cell->Nsoil;
    size_t tmp_Nnode = cell->Nsoil; // Nnode先设为土层节点数，根据雪层和表层数量进行增加
    size_t last_Nsnow = snow->last_Nsnow;
    double coverage = snow->coverage;
    double *T = energy->T;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *last_liq = cell->last_liq;
    double *last_ice = cell->last_ice;
    double *last_moist = cell->last_moist;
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
    double *dtheta_dT = energy->dtheta_dT;
    double *Zsum_snow = snow->Zsum_snow;
    double *dFracLiq_dT = energy->dFracLiq_dT;
    double *last_totmatric = cell->last_totmatric;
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

    // 更新雪层性质
    for (i = 0; i < Nsnow; i++) {
        theta_ice[i] = min(1.0, pack_ice[i] / (dz_snow[i] * coverage * CONST_RHOICE));
        snow_porosity[i] = 1.0 - theta_ice[i];
        theta_liq[i] = min(snow_porosity[i], pack_liq[i] / (dz_snow[i] * coverage * CONST_RHOFW));
        theta_moist[i] = theta_ice[i] + theta_liq[i];
        double SnowMass = pack_ice[i] + pack_liq[i];
        snow_frac[i] = pack_ice[i] / SnowMass;
        density[i] = pack_ice[i] / (dz_snow[i] * coverage);
    }

    // update new snow layer properties
    if (Nsnow != last_Nsnow) {
        double tmp_dliqdT[MAX_NODES] = {0};
        double tmp_dFracdT[MAX_NODES] = {0};
        for (i = 0; i < cell->Nnode; i++) {
            tmp_dliqdT[i] = dtheta_dT[i];
            tmp_dFracdT[i] = dFracLiq_dT[i];
        }
        for (i = 0; i < cell->Nnode; i++) {
            if (i < Nsnow) {
                T[i] = pack_T[i];
                dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, pack_T[i], 0.0);
                dtheta_dT[i] = dFracLiq_dT[i] * theta_moist[i];
            }
            else if (i == Nsnow && cell->h2osfc > param.TOL_A) {
                last_Nsnow++;
                T[i] = cell->h2osfc_T;
                dFracLiq_dT[i] = SnowFreezingCurve(DERILIQ_FLAG, cell->h2osfc_T, 0.0);
                dtheta_dT[i] = dFracLiq_dT[i] * cell->h2osfc;
            }
            else {
                nidx = i - tmp_Nsnow;
                oidx = i - tmp_Nsnow + last_Nsnow;
                T[i] = soil_T[nidx];
                dFracLiq_dT[i] = tmp_dFracdT[oidx];
                dtheta_dT[i] = tmp_dliqdT[oidx];
            }
        }

        // update the Cs_node for the new snow layer
        prepare_full_energy(pressure,
                            cell, energy,
                            snow, soil_con);
    }

    // update the last time step values
    for (i = 0; i < tmp_Nnode; i++) {
        last_T[i] = T[i];
        last_enthalpy[i] = enthalpy[i];
    }

    // Update soil layer states
    if (cell->IS_GLAC || cell->IS_WET) {
        for (i = 0; i < Nsoil; i++) {
            last_liq[i] = liq[i];
            last_ice[i] = ice[i];
            last_moist[i] = moist[i];
            last_totmatric[i] = total_matric[i];
        }
    }

    // Update snow states
    for (i = 0; i < Nsnow; i++) {
        last_thtice[i] = theta_ice[i];
        last_thtliq[i] = theta_liq[i];
        last_snowfrac[i] = snow_frac[i];
        last_thtmoist[i] = theta_moist[i];
    }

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

    }

    // 删除融化的雪层数据
    if (last_Nsnow > Nsnow) {
        for (i = tmp_Nnode; i < old_Nnode; i++) {
            T[i] = 0.0;
            last_T[i] = 0.0;
            enthalpy[i] = 0.0;
            dtheta_dT[i] = 0.0;
            dFracLiq_dT[i] = 0.0;
            last_enthalpy[i] = 0.0;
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