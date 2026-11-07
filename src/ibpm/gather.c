#include "config.h"

#include <petscdm.h>
#include <petscdmda.h>
#include <petscdmcomposite.h>

PetscErrorCode myDMCompositeGather(DM dm, Vec gvec, Vec v1, Vec v2, Vec v3){
    DMCompositeGather( dm, gvec, INSERT_VALUES , v1, v2, v3);
    return 0;
}

PetscErrorCode myDMCompositeGetLocalVectors(DM dm, Vec *v1, Vec *v2, Vec *v3){
    DMCompositeGetLocalVectors( dm, *v1, *v2, *v3);
    return 0;
}

PetscErrorCode myDMCompositeScatter(DM dm, Vec gvec, Vec v1, Vec v2, Vec v3){
    DMCompositeScatter( dm, gvec, v1, v2, v3);
    return 0;
}

int testing_c( int i){
    printf("\n I receieved this number from FORTRAN:  %d\n", i);
    return 0;
}
