/******************************************************************************
 * @section DESCRIPTION
 *
 * Calculate snowpack hydrology processes (sublimation/frost, evaporation/dew,
 * meltwater) and update snowpack ice and liquid water content.
 *****************************************************************************/

#include "vic_run.h"

/*****************************************************************************
  * @brief   Calculate snowpack hydrology processes (sublimation/frost,
  *          evaporation/dew, meltwater) and update snowpack ice and liquid
  *          water content.
 *****************************************************************************/
int
snow_hydrology(double             step_dt,
               force_data_struct *force,
               energy_bal_struct *energy,
               cell_data_struct  *cell,
               snow_data_struct  *snow,        
               soil_con_struct   *soil_con)
{
    /* initialize */
    size_t Nsnow = snow->Nsnow;
    double vapor_grnd = 0.0;
    double snow_sublim = 0.0;
    double snowfrost = 0.0;
    double snow_evap = 0.0;
    double snow_dew = 0.0;
    double soil_evap = 0.0;
    double soil_dew = 0.0;
    double soil_sublim = 0.0;
    double soilfrost = 0.0;
    double LatentVapGrnd = energy->LatentVapGrnd;
    // 指针赋值
    double rainfall = force->rainf;
    double coverage = snow->coverage;          
    double *liq = cell->liq;
    double *ice = cell->ice;
    double *moist = cell->moist;
    double *excess_ice = cell->excess_ice;
    double *dz_soil = soil_con->dz_soil;
    double *Wsat_node = soil_con->Wsat_node;
    double *pack_ice = snow->pack_ice;
    double *pack_liq = snow->pack_liq;

    /** compute soil/snow surface evap,
        dew rate based on energy flux. **/
    // positive part of ground latent heat
    double snow_limit = 0.0, soil_limit = 0.0;
    double bare_frac = 1.0 - coverage;
    if (Nsnow > 0) {
        vapor_grnd = energy->LatentSnow / LatentVapGrnd; // mm/s
        if (vapor_grnd >= 0.0) {
            if (pack_ice[0] + pack_liq[0] > 0.0) {
                snow_evap = max(vapor_grnd * (pack_liq[0] / 
                                (pack_ice[0] + pack_liq[0])), 0.0); // mm/s
            }
            else {
                snow_evap = 0.0;
            }
            snow_sublim = vapor_grnd - snow_evap;
        }
        else {
            if (energy->Tgrnd >= CONST_TKFRZ) {
                snow_dew = fabs(vapor_grnd); // mm/s
            }
            else {
                snowfrost = fabs(vapor_grnd); // mm/s
            }
        }
        snow_limit = (pack_liq[0] + pack_ice[0]) / (coverage * step_dt);
        if (vapor_grnd > snow_limit) {
            snow_evap = max(pack_liq[0] / (coverage * step_dt), 0.0);
            snow_sublim = max(pack_ice[0] / (coverage * step_dt), 0.0);
            energy->LatentSnow = snow_limit * LatentVapGrnd;
            energy->SensibleSnow += (vapor_grnd - snow_limit) * LatentVapGrnd;
        }
        // update soil energy fluxes
        vapor_grnd = energy->LatentSoil / LatentVapGrnd; // mm/s
        if (vapor_grnd >= 0.0) {
            if (moist[0] > 0.0) {
                soil_evap = max(vapor_grnd * (liq[0] / moist[0]), 0.0); // mm/s
            }
            else {
                soil_evap = 0.0;
            }
            soil_sublim = vapor_grnd - soil_evap;
        }
        else {
            if (energy->Tgrnd >= CONST_TKFRZ) {
                soil_dew = fabs(vapor_grnd); // mm/s
            }
            else {
                soilfrost = fabs(vapor_grnd); // mm/s
            }
        }
        if (1.0 - coverage > 0.0) {
            if (soilfrost > 0.0) {
                soil_limit = max(Wsat_node[0] - moist[0], 0.0) *
                            dz_soil[0] * MM_PER_M /
                            (bare_frac * step_dt);

                if (soilfrost > soil_limit) {
                    soilfrost -= soil_limit;
                    snow->swq += soilfrost * step_dt * bare_frac;
                    soilfrost = soil_limit;
                }
            }
            soil_limit = moist[0] * dz_soil[0] * MM_PER_M / (bare_frac * step_dt);
            if (vapor_grnd > soil_limit) {
                soil_evap = min(soil_evap, liq[0] * dz_soil[0] * MM_PER_M / (bare_frac * step_dt));
                soil_sublim = min(soil_sublim, (ice[0] + excess_ice[0]) * dz_soil[0] * CONST_RHOICE * MM_PER_M / 
                                CONST_RHOFW / (bare_frac * step_dt));
                double soil_actual = min(soil_evap + soil_sublim, soil_limit);
                if (soil_evap + soil_sublim > soil_actual) {
                    soil_sublim = max(soil_actual - soil_evap, 0.0);
                }
                energy->LatentSoil = soil_actual * LatentVapGrnd;
                energy->SensibleSoil += (vapor_grnd - soil_actual) * LatentVapGrnd;
            }
        }
        energy->latent = energy->LatentSnow * coverage + energy->LatentSoil * bare_frac;
        energy->sensible = energy->SensibleSnow * coverage + energy->SensibleSoil * bare_frac;
    }
    else {
        vapor_grnd = energy->latent / LatentVapGrnd; // mm/s
        if (vapor_grnd >= 0.0) {
            snow_sublim = 0.0;
            snow_evap = 0.0;
            if (snow->swq > 0.0 && coverage > 0.0) {
                snow_sublim = vapor_grnd;
                snow_limit = snow->swq / (coverage * step_dt);
                if (snow_sublim > snow_limit) {
                    snow_sublim = snow_limit;
                }
            }
            // bare ground flux
            soil_evap = 0.0;
            soil_sublim = 0.0;
            if (1.0 - coverage > 0.0) {
                if (moist[0] > 0.0) {
                    soil_evap = max(vapor_grnd * (liq[0] / moist[0]), 0.0);
                }
                soil_sublim = vapor_grnd - soil_evap;
                soil_limit = moist[0] * dz_soil[0] * MM_PER_M / (bare_frac * step_dt);
                if (vapor_grnd > soil_limit) {
                    soil_evap = min(soil_evap, liq[0] * dz_soil[0] * MM_PER_M /
                                    (bare_frac * step_dt));
                    soil_sublim = min(soil_sublim, (ice[0] + excess_ice[0]) * dz_soil[0] * 
                                CONST_RHOICE / CONST_RHOFW * MM_PER_M / (bare_frac * step_dt));
                    double soil_actual = min(soil_evap + soil_sublim, soil_limit);
                    if (soil_evap + soil_sublim > soil_actual) {
                        soil_sublim = max(soil_actual - soil_evap, 0.0);
                    }
                }
            }
        }
        else {
            if (coverage > 0.0) {
                if (energy->Tgrnd >= CONST_TKFRZ) {
                    snow_dew = fabs(vapor_grnd);
                }
                else {
                    snowfrost = fabs(vapor_grnd);
                }
            }
            if (1.0 - coverage > 0.0) {
                if (energy->Tgrnd >= CONST_TKFRZ) {
                    soil_dew = fabs(vapor_grnd);
                }
                else {
                    soilfrost = fabs(vapor_grnd);
                }
                if (soilfrost > 0.0) {
                    soil_limit = max(Wsat_node[0] - moist[0], 0.0) *
                                dz_soil[0] * MM_PER_M /
                                (bare_frac * step_dt);

                    if (soilfrost > soil_limit) {
                        soilfrost -= soil_limit;
                        snow->swq += soilfrost * step_dt * bare_frac;
                        soilfrost = soil_limit;
                    }
                }
            }
        }
        /* actual cell-average latent heat flux after snow/soil water limitation */
        double vapor_actual = 0.0;
        if (vapor_grnd >= 0.0) {
            vapor_actual = coverage * (snow_evap + snow_sublim) +
                        bare_frac * (soil_evap + soil_sublim);
        } else {
            vapor_actual = coverage * (snow_dew + snowfrost) +
                        bare_frac * (soil_dew + soilfrost);
            vapor_actual = -vapor_actual; // 凝结为负通量
        }
        /* conserve total energy flux. The difference between evaporation demand
           and actual evaporation is returned to sensible heat. */
        if (fabs(vapor_actual) < fabs(vapor_grnd)) {
            energy->latent = vapor_actual * LatentVapGrnd;
            energy->sensible += (vapor_grnd - vapor_actual) * LatentVapGrnd;
        } else {
            energy->latent = vapor_actual * LatentVapGrnd;
        }
    }

    /*******************************
      Snowpack hydrology processes
    *******************************/
    snow->snowaccum += (snowfrost + snow_dew) * step_dt * coverage;
    snow->snowaccum = max(snow->swq, snow->snowaccum);
    // soil layer evaporation/deposition
    double soil_inflow = (soil_dew - soil_evap + rainfall) * step_dt * (1.0 - coverage);
    if (soil_inflow < 0.0) {
        cell->soil_inflow = 0.0;
    }
    else {
        cell->soil_inflow = soil_inflow;
    }

    // === 损失项（正值） ===
    cell->soil_evap = soil_evap;       // 裸土蒸发
    cell->soil_sublim = soil_sublim;   // 裸土升华
    snow->snow_evap = snow_evap;       // 雪面蒸发
    snow->snow_sublim = snow_sublim;   // 雪面升华

    // === 收入项（负值） ===
    cell->soil_dew = soil_dew;         // 裸土露水
    cell->soil_frost = soilfrost;      // 裸土霜凝华
    snow->snow_dew = snow_dew;         // 雪面露水
    snow->snow_frost = snowfrost;      // 雪面霜凝华

    cell->evap = (soil_evap + soil_sublim - soil_dew - soilfrost) * (1.0 - coverage) + 
                 (snow_evap + snow_sublim - snow_dew - snowfrost) * coverage;

    return (0);
}