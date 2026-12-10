cmake_minimum_required(VERSION 3.20)
project(ridge_storm_drawdown LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(inspect_curve tools/inspect_curve.cpp)
target_compile_features(inspect_curve PRIVATE cxx_std_20)
target_compile_options(inspect_curve PRIVATE -Wall -Wextra -Wpedantic)

add_executable(gauge_records tools/gauge_records.cpp)
target_compile_features(gauge_records PRIVATE cxx_std_20)

add_executable(gate_dispatch tools/gate_dispatch.cpp)
target_compile_features(gate_dispatch PRIVATE cxx_std_20)

add_executable(schedule tools/schedule.cpp)
target_include_directories(schedule PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(schedule PRIVATE cxx_std_20)
target_compile_options(schedule PRIVATE -Wall -Wextra -Wpedantic)

enable_testing()
add_test(NAME curve_1 COMMAND inspect_curve "${CMAKE_CURRENT_SOURCE_DIR}/data/reference.csv" low-break 36)
add_test(NAME curve_2 COMMAND inspect_curve "${CMAKE_CURRENT_SOURCE_DIR}/data/reference.csv" high-break 36)
add_test(NAME branch_stage COMMAND gauge_records "${CMAKE_CURRENT_SOURCE_DIR}/data/stage_credential_records.csv" flow-south-hold 520)
set_tests_properties(branch_stage PROPERTIES PASS_REGULAR_EXPRESSION "2[.]198292.*[+]0[.]717540")
add_test(NAME independent_flow COMMAND gauge_records "${CMAKE_CURRENT_SOURCE_DIR}/data/stage_credential_records.csv" control-common 433)
set_tests_properties(independent_flow PROPERTIES PASS_REGULAR_EXPRESSION "2[.]257.*[+]0[.]692")
add_test(NAME invariants COMMAND schedule check --data "${CMAKE_CURRENT_SOURCE_DIR}/data")
add_test(NAME arrivals COMMAND schedule arrivals --data "${CMAKE_CURRENT_SOURCE_DIR}/data" --north N-4 --south S-6)
set_tests_properties(arrivals PROPERTIES PASS_REGULAR_EXPRESSION "路口")
