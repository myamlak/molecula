cmake_minimum_required(VERSION 3.27)
project(molecula_consumer LANGUAGES CXX)
find_package(molecula 0.5.0 CONFIG REQUIRED)
add_executable(molecula-consumer main.cpp)
target_compile_features(molecula-consumer PRIVATE cxx_std_23)
target_link_libraries(molecula-consumer PRIVATE molecula::molecule)

if (TARGET molecula::mass AND TARGET molecula::connectivity
        AND TARGET molecula::connectivity_boost AND TARGET molecula::basisset
        AND TARGET molecula::symmetry)
    add_executable(molecula-optional-consumer optional_main.cpp)
    target_compile_features(molecula-optional-consumer PRIVATE cxx_std_23)
    target_link_libraries(molecula-optional-consumer PRIVATE
        molecula::mass molecula::connectivity molecula::connectivity_boost
        molecula::basisset molecula::symmetry)
endif()
