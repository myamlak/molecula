cmake_minimum_required(VERSION 3.27)
project(molecula VERSION 0.2.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CTest)

# molecula is also consumed as static archives inside qcx's optional unified
# shared image; compile every archive as PIC so that consumer mode is viable.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(MOLECULA_BUILD_MASS "Build Eigen-backed mass properties" OFF)
option(MOLECULA_BUILD_CONNECTIVITY "Build standard-library covalent-radius connectivity" OFF)
option(MOLECULA_BUILD_SYMMETRY "Build Eigen-backed point-group/SALC support" OFF)
option(MOLECULA_BUILD_BASISSET "Build the NWChem basis/ECP parser" OFF)
option(MOLECULA_BUILD_BOOST_ADAPTER "Build the optional Boost.Graph adapter" OFF)
option(MOLECULA_BUILD_TESTS "Build tests" ON)
option(MOLECULA_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

if (MOLECULA_BUILD_SYMMETRY OR MOLECULA_BUILD_BASISSET)
    message(FATAL_ERROR
        "MOLECULA_BUILD_SYMMETRY and MOLECULA_BUILD_BASISSET are not yet available")
endif()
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

if (MOLECULA_BUILD_BOOST_ADAPTER)
    find_package(Boost CONFIG REQUIRED COMPONENTS graph)
    add_library(molecula_connectivity_boost src/connectivity/boost_adapter.cpp)
    add_library(molecula::connectivity_boost ALIAS molecula_connectivity_boost)
    set_target_properties(molecula_connectivity_boost
        PROPERTIES EXPORT_NAME connectivity_boost)
    target_compile_features(molecula_connectivity_boost PUBLIC cxx_std_23)
    target_include_directories(molecula_connectivity_boost PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(molecula_connectivity_boost
        PUBLIC molecula::connectivity Boost::graph)
    molecula_apply_warnings(molecula_connectivity_boost)
    list(APPEND _molecula_targets molecula_connectivity_boost)
    set(_molecula_need_boost ON)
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
    COMPATIBILITY SameMajorVersion)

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
