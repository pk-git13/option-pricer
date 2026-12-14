cmake_minimum_required(VERSION 3.14)
project(option_pricer CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

add_library(pricer src/black_scholes.cpp src/monte_carlo.cpp)
target_include_directories(pricer PUBLIC include)

add_executable(pricer_demo src/main.cpp)
target_link_libraries(pricer_demo pricer)

enable_testing()
add_executable(pricer_tests tests/test_pricer.cpp)
target_link_libraries(pricer_tests pricer)
add_test(NAME pricer_tests COMMAND pricer_tests)
