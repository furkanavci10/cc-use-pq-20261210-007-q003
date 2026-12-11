cmake_minimum_required(VERSION 3.25)
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  set(CMAKE_CXX_COMPILER /usr/bin/clang++-14 CACHE FILEPATH "C++ compiler")
endif()
project(thermal_handoff LANGUAGES CXX)
option(THERMAL_ASAN "Enable AddressSanitizer" OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
add_compile_options(-Wall -Wextra -Wpedantic -Werror)
if(THERMAL_ASAN)
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address -no-pie)
endif()
add_library(thermal
  model/config.cpp
  thermal/operator.cpp
  thermal/integrate.cpp
  thermal/local/hybrid.cpp
  thermal/local/continue.cpp
  thermal/local/local-report.cpp
  evidence/exposure.cpp
  evidence/field-review.cpp
  evidence/survey.cpp
  continuity/checkpoint.cpp
  continuity/report.cpp
  continuity/files.cpp)
target_include_directories(thermal PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
add_executable(thermal-handoff app/main.cpp)
target_link_libraries(thermal-handoff PRIVATE thermal)
# Independent uniform-grid fine reference: standalone solver, no thermal library.
add_executable(thermal-refref tools/ref_reference.cpp)
target_include_directories(thermal-refref PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
include(CTest)
if(BUILD_TESTING)
  add_executable(thermal-tests tests/main.cpp tests/numerics.cpp tests/continuity.cpp tests/contract.cpp tests/local.cpp)
  target_link_libraries(thermal-tests PRIVATE thermal)
  target_compile_definitions(thermal-tests PRIVATE THERMAL_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  foreach(suite numerics continuity contract local)
    add_test(NAME ${suite} COMMAND thermal-tests ${suite})
  endforeach()
  add_test(NAME representative-boundary COMMAND thermal-handoff run
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  add_test(NAME representative-verification COMMAND thermal-handoff verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  set_tests_properties(representative-verification PROPERTIES DEPENDS representative-boundary)
  add_test(NAME local-handoff-pause COMMAND thermal-handoff pause
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/local-handoff.therm" 1
    "${CMAKE_CURRENT_BINARY_DIR}/local-handoff.checkpoint")
  add_test(NAME local-handoff-refine COMMAND thermal-handoff refine
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/local-handoff.therm"
    "${CMAKE_CURRENT_BINARY_DIR}/local-handoff.checkpoint"
    "${CMAKE_CURRENT_BINARY_DIR}/local-handoff.report")
  set_tests_properties(local-handoff-refine PROPERTIES DEPENDS local-handoff-pause)
  add_test(NAME local-handoff-verify COMMAND thermal-handoff refine-verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/local-handoff.therm"
    "${CMAKE_CURRENT_BINARY_DIR}/local-handoff.checkpoint"
    "${CMAKE_CURRENT_BINARY_DIR}/local-handoff.report")
  set_tests_properties(local-handoff-verify PROPERTIES DEPENDS local-handoff-refine)
endif()
