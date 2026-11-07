# Cell-centred scalar diffusion driver (forward Euler, backward Euler, Crank-Nicolson,
# AB2, MUSCL convection), used to verify the implicit viscous solve.
# Built inside the host framework (see src/ibpm/CMakeLists.txt).

set(KIT_NAME diffusion)

set(KIT_LIBS
    ${PROJECT_NAME}common
    ${PROJECT_NAME}types
    ${PROJECT_NAME}monitor
    ${PROJECT_NAME}io
    ${PROJECT_NAME}struct
    ${PROJECT_NAME}flow
    ${PROJECT_NAME}cutcell
    ${PROJECT_NAME}core
)

add_executable(${KIT_NAME} ccscalar_explicit.f90 diffusion.f90)
target_link_libraries(${KIT_NAME} ${KIT_LIBS})
configure_file(diffusion.in.cmake ${CMAKE_CURRENT_BINARY_DIR}/diffusion.in @ONLY)
configure_file(diffusion.sh.cmake ${CMAKE_CURRENT_BINARY_DIR}/diffusion.sh @ONLY)
