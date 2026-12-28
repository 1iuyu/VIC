/******************************************************************************
* @section DESCRIPTION
*
* This routine update the nodes properties in the vertical direction.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @section PRIVATE_FUNCTION.
*
* Internal helper functions.
******************************************************************************/
enum {
    FIELD_NODE,        /* 长度 = Nnode      */
    FIELD_INTF         /* 长度 = Nnode - 1  */
};

static size_t field_len(int kind, size_t Nnode);
static void update_last_state(energy_bal_struct *energy, cell_data_struct *cell,
                              snow_data_struct *snow);
static void rebuild_energy_nodes(energy_bal_struct *, size_t old_Nsnow, 
                 size_t new_Nsnow, size_t old_Nnode, size_t new_Nnode);

/******************************************************************************
* @section PUBLICLY_FUNCTION.
*
* This routine update the nodes properties in the vertical direction.
******************************************************************************/
void
update_nodes(double             pressure,
             energy_bal_struct *energy,
             cell_data_struct  *cell,
             snow_data_struct  *snow,
             soil_con_struct   *soil_con,
             int               flag)
{
    extern parameters_struct param;
    // initialize variables
    size_t i, nidx;
    size_t Nsnow = snow->Nsnow;
    size_t old_Nnode = cell->Nsoil;
    size_t new_Nsnow = snow->Nsnow;
    size_t new_Nnode = cell->Nsoil; // Nnode先设为土层节点数，根据雪层和表层数量进行增加
    size_t last_Nsnow = snow->last_Nsnow;
    double coverage = snow->coverage;
    double *T = energy->T;
    double *moist = cell->moist;
    double *density = snow->density;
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
    double *zc_snow = snow->zc_snow;
    double *zc_soil = soil_con->zc_soil;
    double *Zsum_soil = soil_con->Zsum_soil;
    double *dtheta_dT = energy->dtheta_dT;
    double *Zsum_snow = snow->Zsum_snow;
    double *dFracLiq_dT = energy->dFracLiq_dT;

    // update the number of nodes
    if (cell->h2osfc > param.TOL_A) {
        new_Nnode++;
        old_Nnode++;
    }
    if (Nsnow > 0) {
        new_Nnode += Nsnow;
        old_Nnode += last_Nsnow;
    }
    // update snow layer properties
    cell->Nnode = new_Nnode;

    if (flag == SNOW_ACCU) {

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
                    nidx = i - new_Nsnow;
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

            // update the last time step values
            update_last_state(energy, cell, snow);
        }
    }
    else if (flag == SNOW_MELT) {
        // snow layer reduced
        if (last_Nsnow > Nsnow) {
            /* remove old snow layers */
            for(i = Nsnow; i < last_Nsnow; i++) {
                dz_snow[i+1] = 0.0;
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
                snow->zc_snow[i+1] = 0.0;
                snow->Zsum_snow[i+1] = 0.0;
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
            }

            /* remove old energy layers */
            rebuild_energy_nodes(energy, last_Nsnow, 
                                 Nsnow, old_Nnode, new_Nnode);

        }
        // update the last time step values
        update_last_state(energy, cell, snow);
    }
}

/******************************************************************************
* @brief   Rebuild the index of the Nnode when the snow layer decreases.
******************************************************************************/
static size_t
field_len(int kind, size_t Nnode)
{
    switch (kind) {
        case FIELD_NODE: return Nnode;
        case FIELD_INTF: return (Nnode > 0) ? Nnode - 1 : 0;
        default:         return 0;
    }
}

/******************************************************************************
* @brief   Rebuild the index of the Nnode when the snow layer decreases.
******************************************************************************/
static void 
rebuild_energy_nodes(energy_bal_struct *energy,
                     size_t old_Nsnow, size_t new_Nsnow,
                     size_t old_Nnode, size_t new_Nnode)
{
    if (old_Nsnow <= new_Nsnow) return;

    #define REBUILD_ONE(p, kind)                                             \
    do {                                                                     \
        double *p_ = (p);                                                    \
        size_t old_len = field_len((kind), old_Nnode);                       \
        size_t new_len = field_len((kind), new_Nnode);                       \
        size_t tail_len = (old_len > old_Nsnow) ? (old_len - old_Nsnow) : 0; \
        if (tail_len > 0)                                                    \
            memmove(p_ + new_Nsnow, p_ + old_Nsnow,                          \
                    tail_len * sizeof(double));                              \
        if (new_len < old_len)                                               \
            memset(p_ + new_len, 0, (old_len - new_len) * sizeof(double));   \
    } while (0)

    REBUILD_ONE(energy->T,               FIELD_NODE);
    REBUILD_ONE(energy->last_T,          FIELD_NODE);
    REBUILD_ONE(energy->enthalpy,        FIELD_NODE);
    REBUILD_ONE(energy->last_enthalpy,   FIELD_NODE);
    REBUILD_ONE(energy->dtheta_dT,       FIELD_NODE);
    REBUILD_ONE(energy->dFracLiq_dT,     FIELD_NODE);
    REBUILD_ONE(energy->Cs_node,         FIELD_NODE);
    REBUILD_ONE(energy->Cm_node,         FIELD_NODE);
    REBUILD_ONE(energy->kappa_node,      FIELD_NODE);
    REBUILD_ONE(energy->dCs_dT,          FIELD_NODE);
    REBUILD_ONE(energy->dCm_dT,          FIELD_NODE);
    REBUILD_ONE(energy->dCs_dtheta,      FIELD_NODE);
    REBUILD_ONE(energy->dkappa_dT,       FIELD_NODE);
    REBUILD_ONE(energy->dkappa_dwat,     FIELD_NODE);
    REBUILD_ONE(energy->dEdW_left,       FIELD_NODE);
    REBUILD_ONE(energy->dEdW_right,      FIELD_NODE);
    REBUILD_ONE(energy->dEdT_left,       FIELD_NODE);
    REBUILD_ONE(energy->dEdT_right,      FIELD_NODE);
    REBUILD_ONE(energy->dWdQ_left,       FIELD_NODE);
    REBUILD_ONE(energy->dWdQ_right,      FIELD_NODE);
    REBUILD_ONE(energy->dWdE_left,       FIELD_NODE);
    REBUILD_ONE(energy->dWdE_right,      FIELD_NODE);
    REBUILD_ONE(energy->kappa_int,       FIELD_INTF);
    REBUILD_ONE(energy->liquid_flux,     FIELD_INTF);
    REBUILD_ONE(energy->vapor_flux,      FIELD_INTF);

    #undef REBUILD_ONE
}

/******************************************************************************
* @brief   This routine should be called after a successful sub-step convergence.
******************************************************************************/
static void
update_last_state(energy_bal_struct *energy,
                  cell_data_struct  *cell,
                  snow_data_struct  *snow)
{
    // initialize variables
    size_t i;
    size_t Nnode = cell->Nnode;
    size_t Nsoil = cell->Nsoil;
    size_t Nsnow = snow->Nsnow;
    double *T = energy->T;
    double *last_T = energy->last_T;
    double *ice = cell->ice;
    double *liq = cell->liq;
    double *total_matric = cell->total_matric;
    double *last_ice = cell->last_ice;
    double *last_liq = cell->last_liq;
    double *moist = cell->moist;
    double *last_moist = cell->last_moist;
    double *last_totmatric = cell->last_totmatric;
    double *theta_ice = snow->theta_ice;
    double *theta_liq = snow->theta_liq;
    double *enthalpy = energy->enthalpy;
    double *last_enthalpy= energy->last_enthalpy;
    double *last_thtice = snow->last_thtice;
    double *last_thtliq = snow->last_thtliq;
    double *theta_moist = snow->theta_moist;
    double *last_thtmoist = snow->last_thtmoist;
    
    // Update thermal states
    for (i = 0; i < Nnode; i++) {
        last_T[i] = T[i];
        last_enthalpy[i] = enthalpy[i];
    }

    // Update soil water states
    for (i = 0; i < Nsoil; i++) {
        last_ice[i] = ice[i];
        last_liq[i] = liq[i];
        last_moist[i] = moist[i];
        last_totmatric[i] = total_matric[i];
    }

    // Update snow states
    for (i = 0; i < Nsnow; i++) {
        last_thtice[i] = theta_ice[i];
        last_thtliq[i] = theta_liq[i];
        last_thtmoist[i] = theta_moist[i];
    }

    // Update last step nodes
    snow->last_Nsnow = snow->Nsnow;
    snow->last_swq = snow->swq;
}