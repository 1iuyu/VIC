/******************************************************************************
* @section DESCRIPTION
*
* Freeing memory for Routing structures.
******************************************************************************/

#include "rout.h"

/******************************************************************************
* @brief   Freeing memory for Routing structures.
******************************************************************************/
void
rout_free(rout_struct       *rout,
          rout_param_struct *rout_param)
{
    free(rout);

    free(rout_param->downstream);
    free(rout_param->indegree);
    free(rout_param->queue);
    free(rout_param->routing_order);
    free(rout_param->source_torow);
    free(rout_param->source_tocol);

    rout_param->downstream = NULL;
    rout_param->indegree = NULL;
    rout_param->queue = NULL;
    rout_param->routing_order = NULL;
    rout_param->source_torow = NULL;
    rout_param->source_tocol = NULL;
}