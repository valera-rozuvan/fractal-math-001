# Independent numerical checks of the paper "Sheet dynamics", in C++ at 256 bits. See README.md.
cmake_minimum_required(VERSION 3.20)
project(cpp_checks LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(CPPCHECKS_BITS 256 CACHE STRING "Mantissa bits of the working precision")

include(cmake/deps.cmake)
find_package(Threads REQUIRED)

# ---------------------------------------------------------------- the paper's definitions, compiled once
add_library(cppchecks_common STATIC
  common/mp.cpp
  common/report.cpp
  common/parallel.cpp
  common/orbit.cpp
  common/continuation.cpp
  common/newton.cpp
  common/bessel.cpp
  common/grid.cpp)
target_include_directories(cppchecks_common PUBLIC common)
target_link_libraries(cppchecks_common PUBLIC cppchecks_deps Threads::Threads)
target_compile_definitions(cppchecks_common PUBLIC CPPCHECKS_BITS=${CPPCHECKS_BITS})
if(MSVC)
  target_compile_options(cppchecks_common PUBLIC /bigobj /permissive- /EHsc /W3)
  target_compile_definitions(cppchecks_common PUBLIC NOMINMAX _CRT_SECURE_NO_WARNINGS)
else()
  target_compile_options(cppchecks_common PUBLIC -Wall -Wextra)
endif()

# ---------------------------------------------------------------- one program per labelled statement
enable_testing()
set(CPPCHECKS_QUICK "" CACHE INTERNAL "")
set(CPPCHECKS_GRID "" CACHE INTERNAL "")

# add_check(<directory> <name> [LABEL quick|grid] [TIMEOUT seconds])
#   quick: seconds to a few minutes.  grid: pixel grids and searches at 256 bits, minutes to an hour.
function(add_check dir name)
  cmake_parse_arguments(A "" "LABEL;TIMEOUT" "" ${ARGN})
  if(NOT A_LABEL)
    set(A_LABEL quick)
  endif()
  if(NOT A_TIMEOUT)
    set(A_TIMEOUT 1800)
  endif()
  add_executable(${name} ${dir}/${name}.cpp)
  target_link_libraries(${name} PRIVATE cppchecks_common)
  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES LABELS ${A_LABEL} TIMEOUT ${A_TIMEOUT})
  if(A_LABEL STREQUAL "grid")
    set(CPPCHECKS_GRID "${CPPCHECKS_GRID};${name}" CACHE INTERNAL "")
  else()
    set(CPPCHECKS_QUICK "${CPPCHECKS_QUICK};${name}" CACHE INTERNAL "")
  endif()
endfunction()
function(add_grid name)
  add_check(grids ${name} LABEL grid TIMEOUT 43200)
endfunction()

include(cmake/programs.cmake)

# ---------------------------------------------------------------- the report: every program, one file
function(write_program_list out)
  set(_files "")
  foreach(prog IN LISTS ARGN)
    if(prog)
      string(APPEND _files "$<TARGET_FILE:${prog}>\n")
    endif()
  endforeach()
  file(GENERATE OUTPUT ${out} CONTENT "${_files}")
endfunction()
write_program_list(${CMAKE_BINARY_DIR}/programs-quick-$<CONFIG>.txt ${CPPCHECKS_QUICK})
write_program_list(${CMAKE_BINARY_DIR}/programs-grid-$<CONFIG>.txt ${CPPCHECKS_GRID})

# report-quick: the quick programs only, into results/report-quick.txt
add_custom_target(report-quick
  COMMAND ${CMAKE_COMMAND}
          -DPROGRAM_LIST_1=${CMAKE_BINARY_DIR}/programs-quick-$<CONFIG>.txt
          -DOUT=${CMAKE_SOURCE_DIR}/results/report-quick.txt
          -DPARTS=${CMAKE_BINARY_DIR}/report-parts
          -P ${CMAKE_SOURCE_DIR}/cmake/report.cmake
  DEPENDS ${CPPCHECKS_QUICK}
  USES_TERMINAL
  COMMENT "Running the quick checks and writing results/report-quick.txt")
# report: everything, into results/report.txt (hours at the paper's sizes)
add_custom_target(report
  COMMAND ${CMAKE_COMMAND}
          -DPROGRAM_LIST_1=${CMAKE_BINARY_DIR}/programs-quick-$<CONFIG>.txt
          -DPROGRAM_LIST_2=${CMAKE_BINARY_DIR}/programs-grid-$<CONFIG>.txt
          -DOUT=${CMAKE_SOURCE_DIR}/results/report.txt
          -DPARTS=${CMAKE_BINARY_DIR}/report-parts
          -P ${CMAKE_SOURCE_DIR}/cmake/report.cmake
  DEPENDS ${CPPCHECKS_QUICK} ${CPPCHECKS_GRID}
  USES_TERMINAL
  COMMENT "Running every check and writing results/report.txt")
