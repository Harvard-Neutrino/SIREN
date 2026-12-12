
#core files
LIST (APPEND injection_SOURCES
    ${PROJECT_SOURCE_DIR}/projects/injection/private/Process.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/Injector.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/InteractionSelection.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/FinalStateProbability.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/Weighter.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/PhaseSpaceDensity.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/MixtureProposal.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/PhaseSpaceDecay.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/PhysicalProposals.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/Isotropic2BodyProposal.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/DetectorDirected2BodyChannel.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/RestFrameEnvelope2BodyChannel.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/OnShellCascadeChannel.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/DetectorDirected3BodyChannel.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/DetectorDirectedAngularSectorChannel.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/DetectorDirectedScatteringChannel.cxx
    ${PROJECT_SOURCE_DIR}/projects/injection/private/GeometryVolume.cxx

)
add_library(SIREN_injection OBJECT ${injection_SOURCES})
set_property(TARGET SIREN_injection PROPERTY POSITION_INDEPENDENT_CODE ON)
target_include_directories(SIREN_injection PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/projects/injection/public/>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(SIREN_injection
    PUBLIC
        photospline
        SIREN_utilities
        SIREN_serialization
        SIREN_math
        SIREN_dataclasses
        SIREN_geometry
        SIREN_detector
        SIREN_interactions
        SIREN_distributions
    PRIVATE
        $<BUILD_INTERFACE:rk_static>
        $<BUILD_INTERFACE:pybind11::module>
)
apply_siren_compile_options(SIREN_injection)


install(DIRECTORY "${PROJECT_SOURCE_DIR}/projects/injection/public/"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING
    PATTERN "*.h"
    PATTERN "*.tcc"
)

package_add_test(UnitTest_Weighter ${PROJECT_SOURCE_DIR}/projects/injection/private/test/Weighter_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
    # The injection headers pull in Pybind11Trampoline.h, so this TU needs the
    # pybind11 headers (header-only; no Python embedding required).
    target_link_libraries(UnitTest_Weighter pybind11::headers)
endif()
package_add_test(UnitTest_InteractionSelection ${PROJECT_SOURCE_DIR}/projects/injection/private/test/InteractionSelection_TEST.cxx)
package_add_test(UnitTest_PhaseSpaceDensity ${PROJECT_SOURCE_DIR}/projects/injection/private/test/PhaseSpaceDensity_TEST.cxx)
package_add_test(UnitTest_MixtureProposal ${PROJECT_SOURCE_DIR}/projects/injection/private/test/MixtureProposal_TEST.cxx)
package_add_test(UnitTest_DecayKinematics ${PROJECT_SOURCE_DIR}/projects/injection/private/test/DecayKinematics_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
    target_link_libraries(UnitTest_InteractionSelection pybind11::headers)
    target_link_libraries(UnitTest_PhaseSpaceDensity pybind11::headers)
    target_link_libraries(UnitTest_MixtureProposal pybind11::headers)
    target_link_libraries(UnitTest_DecayKinematics pybind11::headers)
endif()
# Skip under cibuildwheel: package_add_test is a no-op there, so the following
# target_link_libraries would reference a target that was never created.
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
package_add_test(UnitTest_Injector ${PROJECT_SOURCE_DIR}/projects/injection/private/test/Injector_TEST.cxx)
package_add_test(UnitTest_CharmSerialization ${PROJECT_SOURCE_DIR}/projects/injection/private/test/CharmSerialization_TEST.cxx)
# The injection headers pull in Pybind11Trampoline.h, so these TUs need the
# pybind11 headers (header-only; no Python embedding required).
target_link_libraries(UnitTest_Injector pybind11::headers)
target_link_libraries(UnitTest_CharmSerialization pybind11::headers)
endif()
package_add_test(UnitTest_PhaseSpaceJacobian ${PROJECT_SOURCE_DIR}/projects/injection/private/test/PhaseSpaceJacobian_TEST.cxx)
package_add_test(UnitTest_PhysicalProposals ${PROJECT_SOURCE_DIR}/projects/injection/private/test/PhysicalProposals_TEST.cxx)
package_add_test(UnitTest_PhaseSpaceSerialization ${PROJECT_SOURCE_DIR}/projects/injection/private/test/PhaseSpaceSerialization_TEST.cxx)
package_add_test(UnitTest_VertexWeightingMode ${PROJECT_SOURCE_DIR}/projects/injection/private/test/VertexWeightingMode_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
package_add_test(UnitTest_CCM_HNL ${PROJECT_SOURCE_DIR}/projects/injection/private/test/CCM_HNL_TEST.cxx)
target_link_libraries(UnitTest_CCM_HNL pybind11::embed)
endif()

if(SIREN_BUILD_PYTHON_BINDINGS)
    pybind11_add_module(injection ${PROJECT_SOURCE_DIR}/projects/injection/private/pybindings/injection.cxx)
    target_link_libraries(injection PRIVATE SIREN_python photospline pybind11::module)
    siren_strip_module(injection)
endif()

# Directed proposal regression targets.
package_add_test(UnitTest_DirectedAngularSector ${PROJECT_SOURCE_DIR}/projects/injection/private/test/DirectedAngularSector_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
    target_link_libraries(UnitTest_DirectedAngularSector pybind11::headers)
endif()
package_add_test(UnitTest_DirectedChannels ${PROJECT_SOURCE_DIR}/projects/injection/private/test/DirectedChannels_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
    target_link_libraries(UnitTest_DirectedChannels pybind11::headers)
endif()
package_add_test(UnitTest_DirectedValidation ${PROJECT_SOURCE_DIR}/projects/injection/private/test/DirectedValidation_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
    target_link_libraries(UnitTest_DirectedValidation pybind11::headers)
endif()
package_add_test(UnitTest_InvariantMassMapping ${PROJECT_SOURCE_DIR}/projects/injection/private/test/InvariantMassMapping_TEST.cxx)
if(NOT CIBUILDWHEEL AND NOT DEFINED SKBUILD)
    target_link_libraries(UnitTest_InvariantMassMapping pybind11::headers)
endif()

package_add_test(UnitTest_DirectedSerialization ${PROJECT_SOURCE_DIR}/projects/injection/private/test/DirectedSerialization_TEST.cxx)
