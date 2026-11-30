/******************************************************************************
* @section DESCRIPTION
*
* Calculates the heat flux advected from precipitation to vegetation and ground
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @brief    Calculates the heat flux advected from precipitation
******************************************************************************/
void
AdvectedEnergy(force_data_struct *force,
               energy_bal_struct *energy,
               cell_data_struct  *cell,
               veg_var_struct    *veg_var)
{
    /* initialization */
    double AdvectOver = 0.0;
    double AdvectGrnd = 0.0;
    double AdvectSub = 0.0;
    double wet_bulb = force->wet_bulb;
    double snowfall = force->snowf;
    double rainfall = force->rainf;
    double fcanopy = veg_var->fcanopy;
    double Tgrnd = energy->Tgrnd;
    
    if (cell->IS_VEG || cell->IS_URBAN) {
        double fcanopy = veg_var->fcanopy;
        double Tfoliage = energy->Tfoliage;
        double RainThroughFall = veg_var->RainThroughFall;
        double SnowThroughFall = veg_var->SnowThroughFall;
        double RainDrip = veg_var->RainDrip;
        double SnowDrip = veg_var->SnowDrip;
        double air2can = 0.0;
        double air2grnd = 0.0;
        double can2grnd = 0.0;

        /* Heat advection for liquid rainfall */
        air2can = rainfall * fcanopy * CONST_CPFWICE / MM_PER_M * (wet_bulb - Tfoliage);
        air2grnd = RainThroughFall * CONST_CPFWICE / MM_PER_M * (wet_bulb - Tgrnd);
        can2grnd = RainDrip * CONST_CPFWICE / MM_PER_M * (Tfoliage - Tgrnd);

        /* Heat advection for snowfall */
        air2can += snowfall * fcanopy * CONST_CPICE / MM_PER_M * (wet_bulb - Tfoliage);
        air2grnd += SnowThroughFall * CONST_CPICE / MM_PER_M * (wet_bulb - Tgrnd);
        can2grnd += SnowDrip * CONST_CPICE / MM_PER_M * (Tfoliage - Tgrnd);

        /* net heat advection */
        AdvectOver = air2can - can2grnd;
        AdvectGrnd = air2grnd;
        AdvectSub = can2grnd;

        /* adjust for fcanopy */
        if (fcanopy > 0.0 && fcanopy < 1.0) {
            AdvectGrnd /= fcanopy;
            AdvectSub /= (1 - fcanopy); 
        }
        else if (fcanopy <= 0) {
            AdvectOver = 0.0;
            AdvectSub = 0.0;
            AdvectGrnd += AdvectSub;
        }
        else {
            AdvectGrnd = 0.0;
        }
    }
    else if (cell->IS_GLAC || cell->IS_WET) {
        /* Heat advection for liquid rainfall */
        AdvectGrnd = rainfall / MM_PER_M * CONST_CPFWICE * (wet_bulb - Tgrnd);
        /* Heat advection for snowfall */
        AdvectGrnd += snowfall / MM_PER_M * CONST_CPICE * (wet_bulb - Tgrnd);       
    }

    /* Put some artificial limits here for stability */
    energy->AdvectOver = max(-20.0, min(20.0, AdvectOver));
    energy->AdvectGrnd = max(-20.0, min(20.0, AdvectGrnd));
    energy->AdvectSub = max(-20.0, min(20.0, AdvectSub));
    if (cell->IS_VEG) {
        energy->advection = fcanopy * energy->AdvectSub + (1.0 - fcanopy) * 
                            energy->AdvectGrnd;
    }
    else {
        energy->advection = energy->AdvectGrnd;
    }

}