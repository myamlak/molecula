set(_molecula_test_sources
    molecule_test.cpp
    elements_test.cpp
)
if (MOLECULA_BUILD_CONNECTIVITY)
    list(APPEND _molecula_test_sources connectivity_test.cpp)
endif()
if (MOLECULA_BUILD_MASS)
    list(APPEND _molecula_test_sources mass_properties_test.cpp)
endif()
if (MOLECULA_BUILD_BOOST_ADAPTER)
    list(APPEND _molecula_test_sources boost_adapter_test.cpp)
endif()

add_executable(molecula-tests ${_molecula_test_sources})
target_link_libraries(molecula-tests PRIVATE
    molecula::molecule GTest::gtest_main)
if (MOLECULA_BUILD_CONNECTIVITY)
    target_link_libraries(molecula-tests PRIVATE molecula::connectivity)
endif()
if (MOLECULA_BUILD_MASS)
    target_link_libraries(molecula-tests PRIVATE molecula::mass)
endif()
if (MOLECULA_BUILD_BOOST_ADAPTER)
    target_link_libraries(molecula-tests PRIVATE molecula::connectivity_boost)
endif()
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
