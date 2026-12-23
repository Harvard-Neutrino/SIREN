
#core files
LIST (APPEND utilities_SOURCES
    ${PROJECT_SOURCE_DIR}/projects/utilities/private/Interpolator.cxx
    ${PROJECT_SOURCE_DIR}/projects/utilities/private/Random.cxx
    ${PROJECT_SOURCE_DIR}/projects/utilities/private/StringManipulation.cxx
    ${PROJECT_SOURCE_DIR}/projects/utilities/private/Unit.cxx
)
add_library(SIREN_utilities OBJECT ${utilities_SOURCES})
set_property(TARGET SIREN_utilities PROPERTY POSITION_INDEPENDENT_CODE ON)
target_include_directories(SIREN_utilities PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/projects/utilities/public/>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

apply_siren_compile_options(SIREN_utilities)

package_add_test(UnitTest_Random ${PROJECT_SOURCE_DIR}/projects/utilities/private/test/Random_TEST.cxx)
package_add_test(UnitTest_Unit ${PROJECT_SOURCE_DIR}/projects/utilities/private/test/Unit_TEST.cxx)


install(DIRECTORY "${PROJECT_SOURCE_DIR}/projects/utilities/public/"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING
    PATTERN "*.h"
    PATTERN "*.tcc"
)

if(SIREN_BUILD_PYTHON_BINDINGS)
    pybind11_add_module(utilities ${PROJECT_SOURCE_DIR}/projects/utilities/private/pybindings/utilities.cxx)
    target_link_libraries(utilities PRIVATE SIREN_python rk_static)
    siren_strip_module(utilities)
endif()
