/******************************************************************************
* @section DESCRIPTION
*
* Header file for rvic routing routines
******************************************************************************/
#ifndef ROUT_RVIC_H
#define ROUT_RVIC_H

#define ROUT_EXT "rout_rvic"

#include "vic_def.h"
#include "vic_driver_shared_image.h"

#define NSUB_HILLSLOPE 5        /* number of sub-timesteps for hillslope routing */
#define NSUB_CHANNEL   3        /* number of sub-timesteps for channel routing */
#define ROUT_EPS       1.0e-14  /* tolerance value for convergence of routing */

/******************************************************************************
 * @brief   Routing Structs
 *****************************************************************************/
typedef struct {
    int *downstream;    /*1d array - downstream outlet index for each source grid cell */
    int *indegree;      /*1d array - number of upstream source grid cells for each source grid cell */
    int *queue;         /*1d array - queue of source grid cells to be processed */
    int *routing_order; /*1d array - order of source grid cells to be processed */
    int *source_torow;  /*1d array - source y location*/
    int *source_tocol;  /*1d array - source x location*/
} rout_param_struct;

/******************************************************************************
 * @brief   main channel Struct
 *****************************************************************************/
typedef struct {
    // state variables
    double erin;         /*scalar - channel inflow (mm/s)*/
    double erout;        /*scalar - channel outflow (mm/s)*/
    double vr;           /*scalar - channel velocity (m/s)*/
    double wr;           /*scalar - channel storage (mm)*/
    double mr;           /*scalar - channel cross-sectional area (m^2)*/
    double yr;           /*scalar - channel depth (m)*/
    double pr;           /*scalar - channel wetted perimeter (m)*/
    double rr;           /*scalar - channel hydraulic radius (m)*/
    double erlateral;    /*scalar - lateral inflow (mm/s)*/
    double dwr;          /*scalar - change in channel storage (mm)*/
    // parameters
    double rslpsqrt;     /*scalar - channel slope (-)*/
    double nr;           /*scalar - Manning's n for the channel*/
    double rlen;         /*scalar - channel length (m)*/
    double rwidth;       /*scalar - channel width (m)*/
    double rwidth0;      /*scalar - channel width at bankfull (m)*/
    double rdepth;       /*scalar - channel depth (m)*/
} main_channel_struct;

/******************************************************************************
 * @brief   subnetwork channel Struct
 *****************************************************************************/
typedef struct {
    // state variables
    double etin;         /*scalar - channel inflow (mm/s)*/
    double etout;        /*scalar - channel outflow (mm/s)*/
    double vt;           /*scalar - channel velocity (m/s)*/
    double wt;           /*scalar - channel storage (mm)*/
    double mt;           /*scalar - channel cross-sectional area (m^2)*/
    double dwt;          /*scalar - change in channel storage (mm)*/
    double yt;           /*scalar - channel depth (m)*/
    double pt;           /*scalar - channel wetted perimeter (m)*/
    double rt;           /*scalar - channel hydraulic radius (m)*/
    // parameters
    double nt;           /*scalar - Manning's n for the channel*/
    double tslpsqrt;     /*scalar - channel slope (-)*/
    double tlen;         /*scalar - channel length (m)*/
    double twidth;       /*scalar - channel width (m)*/
} sub_channel_struct;

/******************************************************************************
 * @brief   hillslope Struct
 *****************************************************************************/
typedef struct {
    // state variables
    double ehout;        /*scalar - hillslope outflow (mm/s)*/
    double yh;           /*scalar - hillslope depth (m)*/
    double nh;           /*scalar - Manning's n for the hillslope*/
    double wh;           /*scalar - hillslope storage (mm)*/
    double dwh;          /*scalar - change in hillslope storage (mm)*/
    // parameters
    double hslpsqrt;     /*scalar - hillslope slope (-)*/
    double hlen;         /*scalar - channel length (m)*/
} hillslope_struct;

/******************************************************************************
 * @brief   main routing Struct
 *****************************************************************************/
typedef struct {
    main_channel_struct main_channel;
    hillslope_struct hillslope;
    sub_channel_struct sub_channel;
    double discharge;               /*scalar - total discharge (m/s)*/
    double runoff;                  /*scalar - total runoff (m/s)*/
    double baseflow;                /*scalar - total baseflow (m/s)*/
    double total_length;            /*scalar - glacier runoff (m/s)*/  
    double upstream;                /*scalar - upstream inflow (m/s)*/
    double drainage_density;        /* drainage density within the cell, [1/m] */
    double acc_area;                /* accumulated upstream area, [m^2] */
    double total_storage_prev;      /*scalar - total storage from previous time step (m)*/
    size_t river_steps;             /* number of sub-timesteps for river routing */
    size_t sub_steps;               /* number of sub-timesteps for subnetwork routing */
} rout_struct;

/******************************************************************************
* @brief   Function prototypes for the rout_rvic extension
******************************************************************************/
void rout_alloc(rout_struct **rout, rout_param_struct *rout_param); // allocate memory
void rout_init(rout_struct *rout, rout_param_struct *rout_param);   // initialize model parameters from parameter files
void rout_run(double ***out_data, rout_struct *rout, atmos_data_struct *atmos,
              rout_param_struct *rout_param);                       // run routing over the domain
void rout_free(rout_struct *rout, rout_param_struct *rout_param);   // free memory

/******************************************************************************
* @brief   Convolution function adapted from the RVIC scheme
******************************************************************************/
int rout_rhysics(size_t, double, rout_struct *rout);
double GRMR(double, double);
double GRPT(double, double);
double GRHT(double, double);
double GRHR(double, double, double, double);
double GRPR(double, double, double, double);
double GRRR(double, double);
double CRVRMAN_nosqrt(double, double, double);
double CREHT_nosqrt(double, double, double, double);

#endif
