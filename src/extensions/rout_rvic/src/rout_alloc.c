/******************************************************************************
* @section DESCRIPTION
*
* Allocate memory for Routing structures.
******************************************************************************/

#include "rout.h"

/******************************************************************************
* @brief   Allocate memory for Routing structures.
******************************************************************************/
void
rout_alloc(rout_struct      **rout,
           rout_param_struct *rout_param)
{
    extern domain_struct local_domain;
    size_t ncells_active = local_domain.ncells_active;

    // Allocate memory in rout_struct
    *rout = calloc(ncells_active, sizeof(**rout));
    check_alloc_status(*rout, "Memory allocation error.");

    // Allocate memory in rout param_struct
    rout_param->downstream = calloc(ncells_active, sizeof(*rout_param->downstream));
    check_alloc_status(rout_param->downstream, "Memory allocation error.");
    rout_param->indegree = calloc(ncells_active, sizeof(*rout_param->indegree));
    check_alloc_status(rout_param->indegree, "Memory allocation error.");
    rout_param->queue = calloc(ncells_active, sizeof(*rout_param->queue));
    check_alloc_status(rout_param->queue, "Memory allocation error.");
    rout_param->routing_order = calloc(ncells_active, sizeof(*rout_param->routing_order));
    check_alloc_status(rout_param->routing_order, "Memory allocation error.");
    rout_param->source_torow = calloc(ncells_active, sizeof(*rout_param->source_torow));
    check_alloc_status(rout_param->source_torow, "Memory allocation error.");
    rout_param->source_tocol = calloc(ncells_active, sizeof(*rout_param->source_tocol));
    check_alloc_status(rout_param->source_tocol, "Memory allocation error.");
}