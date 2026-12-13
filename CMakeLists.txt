cmake_minimum_required(VERSION 3.24)
project(PIZ VERSION 0.1.0 LANGUAGES CXX)

option(PIZ_BUILD_TESTS "Build PIZ unit tests" ON)
option(PIZ_ENABLE_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(piz_engine
    src/engine/particle.cpp
    src/engine/particle_collision.cpp
    src/engine/gravity_field.cpp
    src/engine/sph_fluid.cpp
    src/engine/wave_field.cpp
    src/engine/rigid_body.cpp
    src/engine/simulation.cpp
)
target_include_directories(piz_engine PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(piz_engine PUBLIC cxx_std_20)

if(MSVC)
    target_compile_options(piz_engine PRIVATE /W4 /permissive-)
    if(PIZ_ENABLE_WARNINGS_AS_ERRORS)
        target_compile_options(piz_engine PRIVATE /WX)
    endif()
else()
    target_compile_options(piz_engine PRIVATE -Wall -Wextra -Wpedantic)
    if(PIZ_ENABLE_WARNINGS_AS_ERRORS)
        target_compile_options(piz_engine PRIVATE -Werror)
    endif()
endif()

if(WIN32)
    add_executable(piz_desktop WIN32 src/app/winmain.cpp)
    target_link_libraries(piz_desktop PRIVATE piz_engine user32 gdi32)
    target_compile_definitions(piz_desktop PRIVATE UNICODE _UNICODE WIN32_LEAN_AND_MEAN NOMINMAX)
endif()

if(PIZ_BUILD_TESTS)
    enable_testing()
    add_executable(piz_engine_tests
        tests/test_main.cpp
        tests/test_vector2.cpp
        tests/test_particle_collision.cpp
        tests/test_gravity_field.cpp
        tests/test_sph_fluid.cpp
        tests/test_wave_field.cpp
        tests/test_simulation.cpp
        tests/test_rigid_body.cpp
        tests/test_collision.cpp
        tests/test_collision_response.cpp
        tests/test_broadphase.cpp
        tests/test_collision_pipeline.cpp
    )
    target_link_libraries(piz_engine_tests PRIVATE piz_engine)
    add_test(NAME piz_engine_tests COMMAND piz_engine_tests)
endif()

add_executable(piz_engine_benchmarks benchmarks/benchmark_main.cpp)
target_link_libraries(piz_engine_benchmarks PRIVATE piz_engine)
