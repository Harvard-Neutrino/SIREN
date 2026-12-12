
#core files
LIST (APPEND math_SOURCES
    ${PROJECT_SOURCE_DIR}/projects/math/private/Vector3D.cxx
    ${PROJECT_SOURCE_DIR}/projects/math/private/Matrix3D.cxx
    ${PROJECT_SOURCE_DIR}/projects/math/private/Polynomial.cxx
    ${PROJECT_SOURCE_DIR}/projects/math/private/Quaternion.cxx
    ${PROJECT_SOURCE_DIR}/projects/math/private/EulerAngles.cxx
    ${PROJECT_SOURCE_DIR}/projects/math/private/Interpolation.cxx
    ${PROJECT_SOURCE_DIR}/projects/math/private/TwoBodyKinematics.cxx
)
add_library(SIREN_math OBJECT ${math_SOURCES})
set_property(TARGET SIREN_math PROPERTY POSITION_INDEPENDENT_CODE ON)
target_include_directories(SIREN_math PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/projects/math/public/>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/vendor/rk>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

if(${MACOSX})
target_link_libraries(SIREN_math
    PUBLIC
        photospline
        delabella_static
    PRIVATE
        $<BUILD_INTERFACE:rk_static>
        SIREN_serialization
)
else()
target_link_libraries(SIREN_math
    PUBLIC
        photospline
        delabella_static
    PRIVATE
        -Wl,--whole-archive
        $<BUILD_INTERFACE:rk_static>
        -Wl,--no-whole-archive
        SIREN_serialization
)
endif()

apply_siren_compile_options(SIREN_math)


install(DIRECTORY "${PROJECT_SOURCE_DIR}/projects/math/public/"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING
    PATTERN "*.h"
    PATTERN "*.tcc"
)

# Public momentum headers include rk; keep its expected include layout.
install(DIRECTORY "${PROJECT_SOURCE_DIR}/vendor/rk/rk"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING PATTERN "*.hh" PATTERN "*.icc"
)

package_add_test(UnitTest_FourMomentum ${PROJECT_SOURCE_DIR}/projects/math/private/test/FourMomentum_TEST.cxx)
package_add_test(UnitTest_TwoBodyKinematics ${PROJECT_SOURCE_DIR}/projects/math/private/test/TwoBodyKinematics_TEST.cxx)
package_add_test(UnitTest_MathMethods ${PROJECT_SOURCE_DIR}/projects/math/private/test/MathMethods_TEST.cxx)
package_add_test(UnitTest_Polynomial ${PROJECT_SOURCE_DIR}/projects/math/private/test/Polynomial_TEST.cxx)
package_add_test(UnitTest_Quaternion ${PROJECT_SOURCE_DIR}/projects/math/private/test/Quaternion_TEST.cxx)
package_add_test(UnitTest_EulerAngles ${PROJECT_SOURCE_DIR}/projects/math/private/test/EulerAngles_TEST.cxx)
package_add_test(UnitTest_Vector3D ${PROJECT_SOURCE_DIR}/projects/math/private/test/Vector3D_TEST.cxx)
package_add_test(UnitTest_Transform ${PROJECT_SOURCE_DIR}/projects/math/private/test/Transform_TEST.cxx)
package_add_test(UnitTest_InterpolationOperators ${PROJECT_SOURCE_DIR}/projects/math/private/test/InterpolationOperators_TEST.cxx)
package_add_test(UnitTest_Indexing ${PROJECT_SOURCE_DIR}/projects/math/private/test/Indexing_TEST.cxx)
package_add_test(UnitTest_Interpolator ${PROJECT_SOURCE_DIR}/projects/math/private/test/Interpolator_TEST.cxx)

if(SIREN_BUILD_PYTHON_BINDINGS)
    pybind11_add_module(math ${PROJECT_SOURCE_DIR}/projects/math/private/pybindings/math.cxx)
    target_link_libraries(math PRIVATE SIREN_python)
    siren_strip_module(math)
endif()
