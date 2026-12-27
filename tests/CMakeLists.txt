set(_molecula_test_sources
    molecule_test.cpp
    elements_test.cpp
)
set(_molecula_test_libraries molecula::molecule)

if (MOLECULA_BUILD_CONNECTIVITY)
    list(APPEND _molecula_test_sources connectivity_test.cpp)
    list(APPEND _molecula_test_libraries molecula::connectivity)
endif()
if (MOLECULA_BUILD_MASS)
    list(APPEND _molecula_test_sources mass_properties_test.cpp)
    list(APPEND _molecula_test_libraries molecula::mass)
endif()
if (MOLECULA_BUILD_BOOST_ADAPTER)
    list(APPEND _molecula_test_sources boost_adapter_test.cpp)
    list(APPEND _molecula_test_libraries molecula::connectivity_boost)
endif()
if (MOLECULA_BUILD_BASISSET)
    list(APPEND _molecula_test_sources basis_set_test.cpp)
    list(APPEND _molecula_test_libraries molecula::basisset)
endif()
if (MOLECULA_BUILD_SYMMETRY)
    list(APPEND _molecula_test_sources
        symmetry_character_tables_test.cpp
        symmetry_full_group_tables_test.cpp
        symmetry_detection_test.cpp
        symmetry_salc_test.cpp
        symmetry_corpus.cpp
        symmetry_large_molecules.cpp)
    list(APPEND _molecula_test_libraries molecula::symmetry)
endif()

add_executable(molecula-tests ${_molecula_test_sources})
target_link_libraries(molecula-tests PRIVATE
    ${_molecula_test_libraries} GTest::gtest_main)
target_compile_features(molecula-tests PRIVATE cxx_std_23)
molecula_apply_warnings(molecula-tests)
include(GoogleTest)
gtest_discover_tests(molecula-tests)

find_package(Python3 COMPONENTS Interpreter QUIET)
if (Python3_Interpreter_FOUND)
    add_test(NAME elements-regeneration-deterministic
        COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_SOURCE_DIR}/tools/periodic/generate_element_table.py --check
                ${CMAKE_SOURCE_DIR}/include/molecula/molecule/elements.hpp)
endif()
