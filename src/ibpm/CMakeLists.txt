# Immersed boundary projection solver module.
# Built as a subdirectory of the host finite-volume framework, which provides the
# base, types, math, monitor, struct and geotools libraries, the IB_* error-checking
# macros (config.h) and the parallel/grid/flow modules used here.
# Requirements: Fortran 2003 compiler with the C preprocessor, MPI, PETSc >= 3.6.

set(KIT_NAME ibpm)

set(KIT_LIBS
    ${PROJECT_NAME}base
    ${PROJECT_NAME}types
    ${PROJECT_NAME}math
    ${PROJECT_NAME}monitor
    ${PROJECT_NAME}struct
    ${PROJECT_NAME}geotools
)

set(KIT_SRCS
    ibpm.f90
    time_integrator.f90
    mms.f90
    spatial_operator.f90
    exactsolution.f90
    pressure.f90
    bicgstab.f90
    gather.c
)

add_library(${PROJECT_NAME}${KIT_NAME} ${KIT_SRCS})
target_link_libraries(${PROJECT_NAME}${KIT_NAME} ${KIT_LIBS} ${PETSC_LIBRARIES} ${MPI_Fortran_LIBRARIES})
