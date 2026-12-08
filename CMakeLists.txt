cmake_minimum_required(VERSION 3.20 FATAL_ERROR)
cmake_policy(VERSION 3.20)

if(${CMAKE_HOST_SYSTEM_NAME} MATCHES "Darwin")
    set(CMAKE_POLICY_DEFAULT_CMP0042 NEW)
    cmake_policy(SET CMP0042 NEW)
    set(CMAKE_POLICY_DEFAULT_CMP0068 NEW)
    cmake_policy(SET CMP0068 NEW)
    set(MACOSX TRUE)
endif()

# point to appropriate cmake file locations
SET(CMAKE_MODULE_PATH ${CMAKE_CURRENT_LIST_DIR}/cmake ${CMAKE_CURRENT_LIST_DIR}/cmake/Packages)

message(STATUS "CMAKE_PREFIX_PATH: ${CMAKE_PREFIX_PATH}")
message(STATUS "CMAKE_INSTALL_PREFIX: ${CMAKE_INSTALL_PREFIX}")

set(CIBUILDWHEEL "$ENV{CIBUILDWHEEL}")
message(STATUS "CIBUILDWHEEL: ${CIBUILDWHEEL}")


# parse pyproject.toml for the version
include(siren_pyproject)

project(siren VERSION ${SIREN_VERSION} LANGUAGES CXX)

option(SIREN_PYTHON_PACKAGE
    "Build and install the SIREN Python package"
    ON  # default ON, or OFF if you prefer
)
# scikit-build builds a wheel even when the nested CMake wheel target is off.
set(SIREN_BUILD_PYTHON_BINDINGS OFF)
if(SIREN_PYTHON_PACKAGE OR DEFINED SKBUILD)
    set(SIREN_BUILD_PYTHON_BINDINGS ON)
endif()
option(SIREN_NATIVE_PYTHON_CALLBACKS
    "Let the native libSIREN call cross sections, decays and distributions defined in Python. Links the Python runtime."
    OFF)
option(SIREN_WITH_MARLEY "Enable MARLEY support if available" ON)
option(SIREN_REQUIRE_MARLEY "Fail configure if MARLEY requested but not found" OFF)
option(SIREN_WITH_PYTHIA8 "Enable Pythia8 support if available" OFF)
option(SIREN_REQUIRE_PYTHIA8 "Fail configure if Pythia8 requested but not found" OFF)
option(SIREN_WITH_HEPMC3 "Enable HepMC3 output support if available" ON)
option(SIREN_REQUIRE_HEPMC3 "Fail configure if HepMC3 requested but not found" OFF)

# The Python trampolines are compiled for the Python package, and for the
# native library only on request.
set(SIREN_BUILD_PYTHON_CALLBACKS OFF)
if(SIREN_BUILD_PYTHON_BINDINGS OR SIREN_NATIVE_PYTHON_CALLBACKS)
    set(SIREN_BUILD_PYTHON_CALLBACKS ON)
endif()

# include cmake dependencies
include(GNUInstallDirs)
include(ExternalProject)

SET(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
SET(CMAKE_C_STANDARD 99)

# set the build type and appropriate flags
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release")
endif()

function(apply_siren_compile_options target)
    # Check if the target is an INTERFACE target
    get_target_property(target_type ${target} TYPE)
    get_target_property(target_imported ${target} IMPORTED)

    if("${target_type}" STREQUAL "INTERFACE_LIBRARY")
        # Apply compile options to INTERFACE target
        target_compile_options(${target} INTERFACE
            -O2
            -Wall
            -fPIC
            $<$<CONFIG:Debug>:-g>
            $<$<CONFIG:Debug>:-O0>
            $<$<CONFIG:Release>:-O2>
            $<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<CONFIG:Release>>:-s>
            $<$<COMPILE_LANG_AND_ID:CXX,Clang>:-stdlib=libc++>
        )
    elseif(target_imported)
        # Apply compile options to non-INTERFACE target (PRIVATE or PUBLIC)
        target_compile_options(${target} INTERFACE
            -O2
            -Wall
            -fPIC
            $<$<CONFIG:Debug>:-g>
            $<$<CONFIG:Debug>:-O0>
            $<$<CONFIG:Release>:-O2>
            $<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<CONFIG:Release>>:-s>
            $<$<COMPILE_LANG_AND_ID:CXX,Clang>:-stdlib=libc++>
        )
    else()
        # Apply compile options to non-INTERFACE target (PRIVATE or PUBLIC)
        target_compile_options(${target} PRIVATE
            -O2
            -Wall
            -fPIC
            $<$<CONFIG:Debug>:-g>
            $<$<CONFIG:Debug>:-O0>
            $<$<CONFIG:Release>:-O2>
            $<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<CONFIG:Release>>:-s>
            $<$<COMPILE_LANG_AND_ID:CXX,Clang>:-stdlib=libc++>
        )
    endif()
endfunction()

# Helper: strip local symbols from a shared object after build, in non-Debug
# configurations. Safe for both single- and multi-config generators:
#   * Single-config (Make, Ninja): gates on CMAKE_BUILD_TYPE at configure time,
#     because CMAKE_BUILD_TYPE is fixed.
#   * Multi-config (Xcode, Visual Studio, Ninja Multi-Config): gates on
#     $<CONFIG:Debug> at build time, because CMAKE_BUILD_TYPE is empty and
#     the actual config is only known at build time. When the config is
#     Debug, every generator expression evaluates to an empty string, the
#     COMMAND tokens are all empty, and CMake skips the rule.
# Skips silently if CMAKE_STRIP is not available on the host toolchain.
# CMake escapes the ELF origin token when writing install rules.
if(APPLE)
    set(SIREN_RPATH_ORIGIN "@loader_path")
else()
    set(SIREN_RPATH_ORIGIN "$ORIGIN")
endif()

function(siren_strip_module target)
    if(NOT CMAKE_STRIP)
        return()
    endif()
    get_property(_is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
    if(_is_multi_config)
        add_custom_command(TARGET ${target} POST_BUILD
            COMMAND $<$<NOT:$<CONFIG:Debug>>:${CMAKE_STRIP}>
                    $<$<NOT:$<CONFIG:Debug>>:-x>
                    $<$<NOT:$<CONFIG:Debug>>:$<TARGET_FILE:${target}>>
            COMMAND_EXPAND_LISTS
            COMMENT "Stripping local symbols from ${target} (release configs only)")
    elseif(NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
        add_custom_command(TARGET ${target} POST_BUILD
            COMMAND ${CMAKE_STRIP} -x $<TARGET_FILE:${target}>
            COMMENT "Stripping local symbols from ${target}")
    endif()
endfunction()


# load python and pybind11
include(Python)
include(pybind11)

# load project dependencies
include(rk)
include(crundec3)
if(TARGET rk_static)
    apply_siren_compile_options(rk_static)
endif()
if(TARGET rk_shared)
    apply_siren_compile_options(rk_shared)
endif()
if(TARGET crundec_static)
    apply_siren_compile_options(crundec_static)
endif()
include(cereal)
if(TARGET cereal)
    apply_siren_compile_options(cereal)
endif()
set(DELABELLA_BUILD_STATIC ON CACHE BOOL "Build delabella static library" FORCE)
set(DELABELLA_BUILD_SHARED OFF CACHE BOOL "Build delabella shared library" FORCE)
include(delabella)
if(TARGET delabella_static)
    apply_siren_compile_options(delabella_static)
endif()
include(CFITSIO)
if(TARGET CFITSIO::cfitsio)
    apply_siren_compile_options(CFITSIO::cfitsio)
endif()
include(photospline)
if(TARGET photospline)
    apply_siren_compile_options(photospline)
    target_link_libraries(photospline PRIVATE CFITSIO::cfitsio)
endif()
include(googletest)
if(TARGET gtest)
    apply_siren_compile_options(gtest)
endif()
if(TARGET gtest_main)
    apply_siren_compile_options(gtest_main)
endif()
if(TARGET gmock)
    apply_siren_compile_options(gmock)
endif()
include(NamedType)
if(TARGET NamedType)
    apply_siren_compile_options(NamedType)
endif()
include(MARLEY)
if(TARGET MARLEY)
    apply_siren_compile_options(MARLEY)
endif()
include(PYTHIA8)
if(TARGET PYTHIA8)
    apply_siren_compile_options(PYTHIA8)
endif()
include(HepMC3)

# load macros for googletest
include(testing)

# add individual source folders
add_subdirectory(projects/utilities)
add_subdirectory(projects/serialization)
add_subdirectory(projects/math)
add_subdirectory(projects/dataclasses)
add_subdirectory(projects/geometry)
add_subdirectory(projects/detector)
add_subdirectory(projects/interactions)
add_subdirectory(projects/distributions)
add_subdirectory(projects/injection)
add_subdirectory(projects/io)

# Compile the components once, but link separate native and Python libraries.
# Only the Python-callback components use the Python C API. The Python package
# always holds them and resolves those symbols in its host interpreter. The
# native library holds them only with SIREN_NATIVE_PYTHON_CALLBACKS, and then
# needs libpython in its dependencies so that a native dlopen host can load it.
set(SIREN_COMPONENTS
    SIREN_utilities SIREN_serialization SIREN_math SIREN_dataclasses
    SIREN_geometry SIREN_detector SIREN_interactions SIREN_distributions
    SIREN_injection SIREN_io)
set(SIREN_PYTHON_CALLBACK_COMPONENTS
    SIREN_interactions_python SIREN_distributions_python)
function(siren_add_core target)
    add_library(${target} SHARED)
    set_property(TARGET ${target} PROPERTY POSITION_INDEPENDENT_CODE ON)
    target_link_libraries(${target} PUBLIC photospline ${SIREN_COMPONENTS})
    apply_siren_compile_options(${target})
    siren_strip_module(${target})
endfunction()

if(SIREN_BUILD_PYTHON_BINDINGS)
    siren_add_core(SIREN_python)
    target_link_libraries(SIREN_python
        PUBLIC ${SIREN_PYTHON_CALLBACK_COMPONENTS}
        PRIVATE pybind11::module)
    target_compile_definitions(SIREN_python PUBLIC SIREN_HAS_PYTHON_CALLBACKS)
    # Retain the distinct target name on disk: loader-path overrides may contain
    # the standalone libSIREN, which links an embedding Python runtime.
    set_target_properties(SIREN_python PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python"
        ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python")
endif()

if(NOT DEFINED SKBUILD)
    siren_add_core(SIREN)
    set(SIREN_NATIVE_TARGETS SIREN ${SIREN_COMPONENTS})
    if(SIREN_NATIVE_PYTHON_CALLBACKS)
        # Building uses the vendored pybind11. An installed SIREN names only the
        # Python runtime; the pybind11 headers are installed next to SIREN's own.
        target_link_libraries(SIREN PUBLIC
            ${SIREN_PYTHON_CALLBACK_COMPONENTS}
            $<BUILD_INTERFACE:pybind11::embed>
            $<INSTALL_INTERFACE:Python::Python>)
        target_compile_definitions(SIREN PUBLIC SIREN_HAS_PYTHON_CALLBACKS)
        list(APPEND SIREN_NATIVE_TARGETS ${SIREN_PYTHON_CALLBACK_COMPONENTS})
    endif()
    set_target_properties(SIREN PROPERTIES
        INSTALL_RPATH "${SIREN_RPATH_ORIGIN}"
        INSTALL_RPATH_USE_LINK_PATH TRUE)
    if(APPLE)
        set_target_properties(SIREN PROPERTIES INSTALL_NAME_DIR "@rpath")
    endif()

    # This host deliberately links neither SIREN nor Python. The normal test
    # helper links SIREN and would mask a missing native Python dependency.
    # Without SIREN_NATIVE_PYTHON_CALLBACKS the library has no such dependency,
    # and the test then fails if any Python symbol is left in it.
    if(UNIX AND NOT CIBUILDWHEEL)
        add_executable(UnitTest_StandaloneLoad tests/native/StandaloneLoad_TEST.cxx)
        target_link_libraries(UnitTest_StandaloneLoad PRIVATE ${CMAKE_DL_LIBS})
        add_dependencies(UnitTest_StandaloneLoad SIREN)
        add_test(NAME UnitTest_StandaloneLoad
            COMMAND UnitTest_StandaloneLoad $<TARGET_FILE:SIREN>)
    endif()
endif()

if(PACKAGE_SHARED_DEPS)
    message(FATAL_ERROR
        "PACKAGE_SHARED_DEPS cannot produce a relocatable wheel. Use delocate-wheel, "
            "or auditwheel repair as in the cibuildwheel configuration.")
endif()

# Native development installation. Wheel builds select only PythonWheel.
if(TARGET SIREN)
    install(TARGETS ${SIREN_NATIVE_TARGETS}
        EXPORT ${PROJECT_NAME}Config
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
    # SIREN's public headers include these vendored header sets.
    install(DIRECTORY "${PROJECT_SOURCE_DIR}/vendor/cereal/include/cereal"
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
    install(DIRECTORY "${PROJECT_SOURCE_DIR}/vendor/rk/rk"
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        FILES_MATCHING PATTERN "*.hh" PATTERN "*.icc")
    install(DIRECTORY "${PROJECT_SOURCE_DIR}/vendor/crundec3/CRunDec3.1"
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        FILES_MATCHING PATTERN "*.h")
    if(SIREN_NATIVE_PYTHON_CALLBACKS)
        install(DIRECTORY "${PROJECT_SOURCE_DIR}/vendor/pybind11/include/pybind11"
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
    endif()
endif()

# Both wheel entry points install the targets, allowing CMake to replace build
# RPATHs. The core library and photospline share a package-local directory.
if(SIREN_BUILD_PYTHON_BINDINGS)
    set(SIREN_PYTHON_MODULES utilities math dataclasses geometry detector
        interactions distributions injection hepmc3)
    set(SIREN_WHEEL_LIBRARIES SIREN_python photospline)
    if(TARGET spglam)
        list(APPEND SIREN_WHEEL_LIBRARIES spglam)
    endif()
    include(siren_wheel_install)
    siren_install_wheel_libraries(${SIREN_WHEEL_LIBRARIES})
    siren_install_wheel_modules(${SIREN_PYTHON_MODULES})
    install(DIRECTORY ${PROJECT_SOURCE_DIR}/python/
        DESTINATION siren COMPONENT PythonWheel EXCLUDE_FROM_ALL
        PATTERN "__pycache__" EXCLUDE PATTERN "*.pyc" EXCLUDE
        PATTERN ".git*" EXCLUDE)
    install(DIRECTORY ${PROJECT_SOURCE_DIR}/resources
        DESTINATION siren COMPONENT PythonWheel EXCLUDE_FROM_ALL
        PATTERN "__pycache__" EXCLUDE PATTERN "*.pyc" EXCLUDE
        PATTERN ".git*" EXCLUDE)

    include(siren_python_package)
endif()


# Export targets for use in downstream CMake projects
# -----------------------------------------------------------------------------
if(TARGET SIREN)
    include(CMakePackageConfigHelpers)
    # Make importable from build directory
    write_basic_package_version_file(
      "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake"
      VERSION ${PROJECT_VERSION}
      COMPATIBILITY AnyNewerVersion
    )
    export(EXPORT ${PROJECT_NAME}Config FILE "${PROJECT_NAME}Targets.cmake"
           NAMESPACE ${PROJECT_NAME}::)

    # The package file finds what the exported targets name, then loads them.
    set(_config_dir share/${PROJECT_NAME}/cmake)
    set(SIREN_CONFIG_PYTHON_VERSION "${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}")
    # ON or OFF: which optional packages this build of SIREN links.
    # HEPMC3_PACKAGE is ON when HepMC3 was found through its own CMake package
    # file, and OFF when cmake/Packages/HepMC3.cmake searched for it by hand.
    set(SIREN_CONFIG_HEPMC3 OFF)
    set(SIREN_CONFIG_HEPMC3_PACKAGE OFF)
    set(SIREN_CONFIG_ZLIB OFF)
    if(HEPMC3_FOUND)
        set(SIREN_CONFIG_HEPMC3 ON)
        if(HepMC3_DIR)
            set(SIREN_CONFIG_HEPMC3_PACKAGE ON)
        endif()
        if(HEPMC3_HAS_COMPRESSION)
            set(SIREN_CONFIG_ZLIB ON)
        endif()
    endif()
    set(SIREN_CONFIG_MARLEY ${MARLEY_FOUND})
    set(SIREN_CONFIG_PYTHIA8 ${PYTHIA8_FOUND})
    configure_package_config_file(
      "${PROJECT_SOURCE_DIR}/cmake/sirenConfig.cmake.in"
      "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake"
      INSTALL_DESTINATION ${_config_dir}
    )

    # Make importable from install location
    install(FILES
      "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake"
      "${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake"
      DESTINATION ${_config_dir}
    )
    install(EXPORT ${PROJECT_NAME}Config
      FILE "${PROJECT_NAME}Targets.cmake"
      NAMESPACE ${PROJECT_NAME}::
      DESTINATION "${_config_dir}"
    )
endif()

MESSAGE("")
MESSAGE("Done!")
MESSAGE("Run `make` then `make install`")
