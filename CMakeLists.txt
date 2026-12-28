cmake_minimum_required(VERSION 3.27)
project(molecula VERSION 0.4.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# The optional components may also be consumed as static archives inside a
# shared library; compile every archive as PIC so that consumer mode is viable.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(MOLECULA_BUILD_MASS "Build Eigen-backed mass properties" OFF)
option(MOLECULA_BUILD_CONNECTIVITY "Build standard-library covalent-radius connectivity" OFF)
option(MOLECULA_BUILD_SYMMETRY "Build Eigen-backed point-group/SALC support" OFF)
option(MOLECULA_BUILD_BASISSET "Build the NWChem basis/ECP parser" OFF)
option(MOLECULA_BUILD_BOOST_ADAPTER "Build the optional Boost.Graph adapter" OFF)
# Tests default ON only when molecula is the top-level project. A consumer that
# pulls it in through FetchContent or add_subdirectory gets no tests and no
# configure-time GoogleTest download unless it opts in explicitly.
set(_moleculaTestsDefault OFF)
if (PROJECT_IS_TOP_LEVEL)
    set(_moleculaTestsDefault ON)
endif()
option(MOLECULA_BUILD_TESTS "Build tests" ${_moleculaTestsDefault})
option(MOLECULA_FORCE_FLOAT_FALLBACK "Force the locale-independent ParseDouble fallback" OFF)
option(MOLECULA_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

if (MOLECULA_BUILD_BOOST_ADAPTER AND NOT MOLECULA_BUILD_CONNECTIVITY)
    message(FATAL_ERROR
        "MOLECULA_BUILD_BOOST_ADAPTER requires MOLECULA_BUILD_CONNECTIVITY")
endif()

function(molecula_apply_warnings target)
    if (MSVC)
        target_compile_options(${target} PRIVATE /W4)
        if (MOLECULA_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        if (MOLECULA_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE -Werror)
        endif()
    endif()
endfunction()

add_library(molecula_molecule src/molecule/molecule.cpp)
add_library(molecula::molecule ALIAS molecula_molecule)
set_target_properties(molecula_molecule PROPERTIES EXPORT_NAME molecule)
target_compile_features(molecula_molecule PUBLIC cxx_std_23)
target_include_directories(molecula_molecule PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
molecula_apply_warnings(molecula_molecule)

set(_molecula_targets molecula_molecule)
set(_molecula_need_eigen OFF)
set(_molecula_need_boost OFF)

if (MOLECULA_BUILD_CONNECTIVITY)
    add_library(molecula_connectivity src/connectivity/connectivity.cpp)
    add_library(molecula::connectivity ALIAS molecula_connectivity)
    set_target_properties(molecula_connectivity PROPERTIES EXPORT_NAME connectivity)
    target_compile_features(molecula_connectivity PUBLIC cxx_std_23)
    target_include_directories(molecula_connectivity PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(molecula_connectivity PUBLIC molecula::molecule)
    molecula_apply_warnings(molecula_connectivity)
    list(APPEND _molecula_targets molecula_connectivity)
endif()

if (MOLECULA_BUILD_MASS)
    find_package(Eigen3 3.4 CONFIG REQUIRED)
    add_library(molecula_mass src/mass/mass_properties.cpp)
    add_library(molecula::mass ALIAS molecula_mass)
    set_target_properties(molecula_mass PROPERTIES EXPORT_NAME mass)
    target_compile_features(molecula_mass PUBLIC cxx_std_23)
    target_include_directories(molecula_mass PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(molecula_mass PUBLIC molecula::molecule Eigen3::Eigen)
    molecula_apply_warnings(molecula_mass)
    list(APPEND _molecula_targets molecula_mass)
    set(_molecula_need_eigen ON)
endif()

if (MOLECULA_BUILD_SYMMETRY)
    if (NOT MOLECULA_BUILD_MASS)
        message(FATAL_ERROR "MOLECULA_BUILD_SYMMETRY requires MOLECULA_BUILD_MASS")
    endif()
    add_library(molecula_symmetry
        src/symmetry/detection.cpp
        src/symmetry/salc.cpp)
    add_library(molecula::symmetry ALIAS molecula_symmetry)
    set_target_properties(molecula_symmetry PROPERTIES EXPORT_NAME symmetry)
    target_compile_features(molecula_symmetry PUBLIC cxx_std_23)
    target_include_directories(molecula_symmetry PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(molecula_symmetry
        PUBLIC molecula::molecule molecula::mass Eigen3::Eigen)
    molecula_apply_warnings(molecula_symmetry)
    list(APPEND _molecula_targets molecula_symmetry)
endif()

if (MOLECULA_BUILD_BOOST_ADAPTER)
    find_package(Boost CONFIG REQUIRED)
    add_library(molecula_connectivity_boost src/connectivity/boost_adapter.cpp)
    add_library(molecula::connectivity_boost ALIAS molecula_connectivity_boost)
    set_target_properties(molecula_connectivity_boost
        PROPERTIES EXPORT_NAME connectivity_boost)
    target_compile_features(molecula_connectivity_boost PUBLIC cxx_std_23)
    target_include_directories(molecula_connectivity_boost PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(molecula_connectivity_boost
        PUBLIC molecula::connectivity Boost::headers)
    molecula_apply_warnings(molecula_connectivity_boost)
    list(APPEND _molecula_targets molecula_connectivity_boost)
    set(_molecula_need_boost ON)
endif()

if (MOLECULA_BUILD_BASISSET)
    # The standard library's floating-point from_chars is used where the build
    # probes it as usable. Apple's libc++ has none (the integer overloads are
    # deleted for floating types), so the parser carries a locale-independent
    # fallback that validates the decimal grammar and parses through a classic
    # locale stream. MOLECULA_FORCE_FLOAT_FALLBACK exercises that path on every
    # platform; it does not change the parser grammar.
    if (MOLECULA_FORCE_FLOAT_FALLBACK)
        set(_molecula_has_float_from_chars OFF)
    else()
        include(CheckCXXSourceCompiles)
        set(_moleculaSavedRequiredFlags "${CMAKE_REQUIRED_FLAGS}")
        if (MSVC)
            string(APPEND CMAKE_REQUIRED_FLAGS " /std:c++20")
        else()
            string(APPEND CMAKE_REQUIRED_FLAGS " -std=c++20")
        endif()
        check_cxx_source_compiles("
#include <charconv>
#include <system_error>
int main()
{
    double value = 0.0;
    const auto result = std::from_chars(\"0.5\", \"0.5\" + 3, value);
    return result.ec == std::errc{} ? 0 : 1;
}
" _moleculaBasissetFloatingFromChars)
        set(CMAKE_REQUIRED_FLAGS "${_moleculaSavedRequiredFlags}")
        set(_molecula_has_float_from_chars ${_moleculaBasissetFloatingFromChars})
    endif()

    add_library(molecula_basisset src/basisset/basis_set.cpp)
    add_library(molecula::basisset ALIAS molecula_basisset)
    set_target_properties(molecula_basisset PROPERTIES EXPORT_NAME basisset)
    target_compile_features(molecula_basisset PUBLIC cxx_std_23)
    target_include_directories(molecula_basisset PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(molecula_basisset PUBLIC molecula::molecule)
    target_compile_definitions(molecula_basisset PRIVATE
        MOLECULA_HAS_FLOAT_FROM_CHARS=$<BOOL:${_molecula_has_float_from_chars}>)
    molecula_apply_warnings(molecula_basisset)
    list(APPEND _molecula_targets molecula_basisset)
endif()

if (MOLECULA_BUILD_TESTS)
    enable_testing()
    find_package(GTest CONFIG QUIET)
    if (NOT GTest_FOUND)
        include(FetchContent)
        set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
        set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
        set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
        FetchContent_Declare(googletest
            URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.zip
            URL_HASH SHA256=40d4ec942217dcc84a9ebe2a68584ada7d4a33a8ee958755763278ea1c5e18ff)
        FetchContent_MakeAvailable(googletest)
        if (TARGET gtest_main AND NOT TARGET GTest::gtest_main)
            add_library(GTest::gtest_main ALIAS gtest_main)
        endif()
        if (TARGET gtest AND NOT TARGET GTest::gtest)
            add_library(GTest::gtest ALIAS gtest)
        endif()
    endif()
    add_subdirectory(tests)
endif()

configure_package_config_file(
    cmake/molecula-config.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/molecula-config.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/molecula)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/molecula-config-version.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMinorVersion)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(TARGETS ${_molecula_targets} EXPORT moleculaTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(EXPORT moleculaTargets FILE moleculaTargets.cmake
    NAMESPACE molecula:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/molecula)
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/molecula-config.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/molecula-config-version.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/molecula)
