cmake_minimum_required(VERSION 3.20)
project(SubringFDFB LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(SUBRING_FDFB_NATIVE "Enable -march=native compiler optimization" ON)

if(APPLE AND NOT DEFINED OpenMP_ROOT)
    foreach(_omp_prefix /opt/homebrew/opt/libomp /usr/local/opt/libomp)
        if(EXISTS "${_omp_prefix}")
            list(APPEND CMAKE_PREFIX_PATH "${_omp_prefix}")
        endif()
    endforeach()
endif()

find_package(HEXL CONFIG REQUIRED)
find_package(OpenMP COMPONENTS CXX)

add_library(subring_fdfb STATIC
    src/bootstrap.cpp
    src/glwe.cpp
    src/lwe.cpp
)
target_compile_features(subring_fdfb PUBLIC cxx_std_17)
target_include_directories(subring_fdfb PUBLIC src)

target_link_libraries(subring_fdfb PUBLIC HEXL::hexl)
if(OpenMP_CXX_FOUND)
    target_link_libraries(subring_fdfb PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(test_fdfb tests/test_fdfb.cpp)
target_link_libraries(test_fdfb PRIVATE subring_fdfb)

add_executable(bench_fdfb benchmarks/bench_fdfb.cpp)
target_link_libraries(bench_fdfb PRIVATE subring_fdfb)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-march=native" HAS_MARCH_NATIVE)
    foreach(_tgt IN ITEMS subring_fdfb test_fdfb bench_fdfb)
        target_compile_options(${_tgt} PRIVATE -Wall -Wextra)
        if(SUBRING_FDFB_NATIVE AND HAS_MARCH_NATIVE)
            target_compile_options(${_tgt} PRIVATE $<$<CONFIG:Release,RelWithDebInfo>:-march=native>)
        endif()
    endforeach()
endif()

enable_testing()
foreach(t IN ITEMS 16 32 64)
    foreach(mode IN ITEMS sv mv)
        add_test(NAME ${mode}_${t} COMMAND test_fdfb ${t} ${t} ${mode})
        set_tests_properties(${mode}_${t} PROPERTIES RUN_SERIAL TRUE)
    endforeach()
endforeach()
add_test(NAME sv_12_9 COMMAND test_fdfb 12 9 sv)
set_tests_properties(sv_12_9 PROPERTIES RUN_SERIAL TRUE)
add_test(NAME mv_17_7 COMMAND test_fdfb 17 7 mv --funcs=3)
set_tests_properties(mv_17_7 PROPERTIES RUN_SERIAL TRUE)
add_test(NAME sv_multi COMMAND test_fdfb 16 16 sv --funcs=2 --seed=42)
set_tests_properties(sv_multi PROPERTIES RUN_SERIAL TRUE)
add_test(NAME mv_single COMMAND test_fdfb 12 9 mv --funcs=1 --seed=42)
set_tests_properties(mv_single PROPERTIES RUN_SERIAL TRUE)
