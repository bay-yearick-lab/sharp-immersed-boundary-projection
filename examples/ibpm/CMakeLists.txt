# Driver for the fractional-step / immersed boundary projection solver.
# Built inside the host framework (see src/ibpm/CMakeLists.txt).

set(KIT_NAME ibpmdriver)

set(KIT_LIBS
    ${PROJECT_NAME}base
    ${PROJECT_NAME}types
    ${PROJECT_NAME}monitor
    ${PROJECT_NAME}geotools
    ${PROJECT_NAME}io
    ${PROJECT_NAME}core
    ${PROJECT_NAME}struct
    ${PROJECT_NAME}flow
    ${PROJECT_NAME}ibpm
)

add_executable(${KIT_NAME} ibpmdriver.f90)
target_link_libraries(${KIT_NAME} ${KIT_LIBS})
configure_file(ibpmdriver.ini.cmake ${CMAKE_CURRENT_BINARY_DIR}/ibpmdriver.ini @ONLY)
