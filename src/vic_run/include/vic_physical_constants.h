/******************************************************************************
 * @section DESCRIPTION
 *
 * VIC Physical Constants Header File
 *****************************************************************************/

#ifndef VIC_PHYSICAL_CONSTANTS
#define VIC_PHYSICAL_CONSTANTS

/***** Time Conversions *****/
#define DAYS_PER_360DAY_YEAR 360  /**< days in 360day year */
#define DAYS_PER_YEAR 365  /**< days in nonleap year */
#define DAYS_PER_LYEAR 366  /**< days in leap year */
#define DAYS_PER_JYEAR 365.25  /** days in Julian year */
#define HOURS_PER_DAY 24  /**< hours per day */
#define MONTHS_PER_YEAR 12  /**< months per year */
#define MIN_PER_HOUR 60  /**< minutes per hour */
#define MIN_PER_DAY (MIN_PER_HOUR * HOURS_PER_DAY)  /**< hours per day */
#define SEC_PER_MIN 60  /**< seconds per minutes */
#define SEC_PER_HOUR (SEC_PER_MIN * MIN_PER_HOUR)  /**< seconds per hour */
#define SEC_PER_DAY (SEC_PER_HOUR * HOURS_PER_DAY)  /**< seconds per day */

/***** Unit Conversions *****/
#define JOULES_PER_CAL 4.1868  /**< Joules per calorie */
#define GRAMS_PER_KG 1000  /**< grams per kilogram */
#define PA_PER_KPA 1000  /**< Pa per kPa */
#define BAR_PER_KPA 100  /**< bars per kPa */
#define RAD_PER_DEG 0.0174532925  /**< radians per degree */
#define M_PER_KM 1000 /**< meters per kilometer */
#define MM_PER_M 1000  /**< milimeters per meter */
#define CM_PER_M 100  /**< centimeters per meter */
#define MM_PER_CM 10  /**< milimeters per centimeter */
#define MM_PER_IN 25.4  /**< milimeters per inch */
#define IN_PER_M (MM_PER_M / MM_PER_IN)  /**< inches per meter */
#define MOLE_PER_KMOLE 1000 /**< moles per kilomole */
#define FRACT_TO_PERCENT 100
#define PPM_to_MIXRATIO 1.0e-6
#define C_TO_F(t) (t * 9.0 / 5.0) + 32.0
#define K_TO_C(k) ((k) - 273.15)
#define C_TO_K(t) ((t) + 273.15)

/***** Mathematical Constants *****/
#define CONST_PI 3.14159265358979323846

/***** Time Constants *****/
#define CONST_CDAY 86400  /**< seconds in calendar day ~ sec */
#define CONST_SDAY 86164  /**< seconds in siderial day ~ sec */
#define CONST_DDAYS_PER_YEAR 365.2425  /**< decimal days in year */

/***** Oribital Constants *****/
#define CONST_OMEGA (2.0 * CONST_PI / CONST_SDAY)
#define CONST_SECPERRAD 13750.9871  /**< seconds per radian of hour angle */
#define CONST_RADPERDAY 0.017214  /**< radians of Earth orbit per julian day */
#define CONST_RADPERDEG 0.01745329  /**< radians per degree */
#define CONST_MINDECL -0.4092797  /**< minimum declination (radians) */
#define CONST_DAYSOFF 11.25  /**< julian day offset of winter solstice */
#define CONST_OBLIQUITY 0.4090928 /**< earth's obliquity (radians) IAU 1976 (J2000.0) */ 
/***** Physical Constants *****/
#define CONST_REARTH 6.37122e6  /**< radius of the earth ~ m */
#define CONST_SOLAR 1370.0 /**< solar constant (W/m2) */
#define CONST_G 9.80616  /**< (m s-2) standard gravitational accel. */
#define CONST_STEBOL 5.67e-8  /**< Stefan-Boltzmann constant ~ W/m^2/K^4 */
#define CONST_BOLTZ 1.38065e-23  /**< Boltzmann's constant ~ J/K/molecule */
#define CONST_AVOGAD 6.02214e23  /**< Avogadro's number ~ molecules/mol */
#define CONST_KARMAN 0.4  /**< Von Karman constant */
/**< molecular weights */
#define CONST_MWDAIR 0.028966   /**< molecular weight of dry air ~ kg/mol */
#define CONST_MWWV   0.018016   /**< molecular weight of water vapor ~ kg/mol */
#define CONST_MWCO2  0.044011   /**< molecular weight of CO2 ~ kg/mol */
#define CONST_MWAIR  0.02897    /**< molecular weight of air ~ kg/mol */
#define CONST_MWC    0.01201    /**< molecular weight of carbon ~ kg/mol */
/**< gas constants */
#define CONST_RGAS (CONST_AVOGAD * CONST_BOLTZ) /**< Universal gas constant ~ J/K/mol */
#define CONST_RDAIR (CONST_RGAS / CONST_MWDAIR)  /**< Dry air gas constant ~ J/K/kg */
#define CONST_RWV (CONST_RGAS / CONST_MWWV)  /**< Water vapor gas constant 461.269 ~ [J/K/kg] */ 
#define CONST_EPS (CONST_MWWV / CONST_MWAIR)  /**< Ratio of molecular weights */
#define CONST_DEPS (CONST_MWWV / CONST_MWDAIR) /**< ratio of molecular weight of water vapor to dry air */
/**< temperatures */
#define CONST_TKTRIP 273.16  /**< triple point of fresh water ~ K */
#define CONST_TKFRZ 273.15  /**< freezing T of fresh water ~ K */
/**< standard temperature and pressure */
#define CONST_PSTD 101325.0  /**< (Pa) standard pressure at 0.0 m elevation */
#define CONST_PSREF 1000.0  /**< Reference Pressure (mb) */
/**< densities */
#define CONST_RHODAIR (CONST_PSTD / (CONST_RDAIR * CONST_TKFRZ))  /**< density of dry air at STP ~ kg/m^3 */
#define CONST_RHOFW 1.000e3  /**< density of fresh water ~ kg/m^3 */
#define CONST_RHOICE 0.917e3  /**< density of ice ~ kg/m^3 */
#define CONST_RHORATIO (CONST_RHOFW / CONST_RHOICE)  /**< ratio of density of fresh water to ice */
/**< specific heats */
#define CONST_CPMAIR 1.013e3  /**< specific heat capacity of moist air [J/kg/K] */
#define CONST_CPWV 1.810e3  /**< specific heat of water vap ~ J/kg/K */
#define CONST_CPFWICE 4.188e3  /**< specific heat of fresh h2o ~ J/kg/K */
#define CONST_CPICE 2.116e3  /**< specific heat capacity of ice ~ J/kg/K */
#define CONST_CPMINE 0.9e3   /**< specific heat capacity of mineral ~ J/kg/K */
#define CONST_CPORGANIC 1.92e3 /**< specific heat capacity of organic matter [J/kg/K] */
#define CONST_CPDAIR 1.00464e3 /**< specific heat capacity of dry air [J/kg/K] */
#define CONST_CPGRAVEL 0.8e3   /**< specific heat capacity of gravel [J/kg/K] */
#define CONST_CPSOIL 2.0e6     /**< specific heat of soil ~ J/m3/K */
/**< thermal conductivity */
#define CONST_KFWICE 0.57      /**< thermal conductivity of water [W/m/K] */
#define CONST_KICE 2.29        /**< thermal conductivity of ice [W/m/K] */
#define CONST_KDAIR 0.023      /**< thermal conductivity of air [W/m/K] */
#define CONST_KSILT 2.92       /**< thermal conductivity of silts [W/m/K] */
#define CONST_KCLAY 2.92       /**< thermal conductivity of clays [W/m/K] */
#define CONST_KORGANIC 0.25    /**< thermal conductivity of organic matter [W/m/K] */
#define CONST_KQUARTZ 7.7      /**< thermal conductivity for quartz [W/m/K] */
#define CONST_KGRAVEL 8.8      /**< thermal conductivity of saturated granitic rock [W/m/K] */
/**< volumetric heats */
#define CONST_VCPICE_WQ (CONST_CPICE * CONST_RHOFW)  /**< heat capacity of fresh ice per volume of water equivalent ~ J/m^3/K */
#define CONST_VCPFWICE (CONST_CPFWICE * CONST_RHOFW)
/**< latent heats */
#define CONST_LATICE 3.3336e5  /**< latent heat of fusion of water [J/kg] */
#define CONST_LATVAP 2.5104e6  /**< latent heat of vaporization [J/kg] */
#define CONST_LATSUB (CONST_LATICE + CONST_LATVAP)  /**< latent heat of sublimation ~ J/kg */

#define CONST_VAPDIFF 2.12e-5  /**< diffusion coefficient of water vapor molecules under standard conditions (m²/s) */

/**< special values */
#define CONST_SPVAL 1.0e30

#endif
