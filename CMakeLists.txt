cmake_minimum_required(VERSION 3.25)

project(otolithworks
  VERSION 0.2.0
  DESCRIPTION "Fish stock assessment from otoliths, length samples, catches and surveys"
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(OTOLITHWORKS_BUILD_TESTS "Build the test suite" ${PROJECT_IS_TOP_LEVEL})
option(OTOLITHWORKS_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

include(cmake/Warnings.cmake)
include(cmake/Coverage.cmake)
include(cmake/Sanitizers.cmake)
include(GNUInstallDirs)

add_library(otolithworks_core
  src/age_length_key.cpp
  src/age_matrix.cpp
  src/age_reading.cpp
  src/back_calculation.cpp
  src/baranov.cpp
  src/catch_curve.cpp
  src/consistency.cpp
  src/cpue.cpp
  src/depletion.cpp
  src/equilibrium.cpp
  src/forecast.cpp
  src/growth.cpp
  src/growth_compare.cpp
  src/growth_fit.cpp
  src/ini.cpp
  src/json.cpp
  src/length_based.cpp
  src/length_frequency.cpp
  src/length_weight.cpp
  src/mark_recapture.cpp
  src/matrix.cpp
  src/natural_mortality.cpp
  src/ogive.cpp
  src/optimize.cpp
  src/per_recruit.cpp
  src/production.cpp
  src/production_fit.cpp
  src/projection.cpp
  src/random.cpp
  src/recruitment.cpp
  src/reference_points.cpp
  src/regression.cpp
  src/retrospective.cpp
  src/sheet.cpp
  src/simulate.cpp
  src/stats.cpp
  src/stock.cpp
  src/survey.cpp
  src/table.cpp
  src/tagging.cpp
  src/text.cpp
  src/tuning.cpp
  src/units.cpp
  src/vpa.cpp)
add_library(otolithworks::core ALIAS otolithworks_core)
configure_file(cmake/templates/version.hpp.in
  ${PROJECT_BINARY_DIR}/generated/otolithworks/version.hpp @ONLY)
target_include_directories(otolithworks_core PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/generated>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(otolithworks_core PUBLIC cxx_std_20)
otolithworks_warnings(otolithworks_core)
otolithworks_coverage(otolithworks_core)
otolithworks_sanitize(otolithworks_core)

add_library(otolithworks_cli
  src/cli/args.cpp
  src/cli/assessment_commands.cpp
  src/cli/biology_commands.cpp
  src/cli/cli.cpp
  src/cli/common.cpp
  src/cli/file_formats.cpp
  src/cli/forecast_commands.cpp
  src/cli/index_commands.cpp
  src/cli/length_commands.cpp
  src/cli/otolith_commands.cpp
  src/cli/population_commands.cpp
  src/cli/yield_commands.cpp)
add_library(otolithworks::cli ALIAS otolithworks_cli)
target_link_libraries(otolithworks_cli PUBLIC otolithworks::core)
otolithworks_warnings(otolithworks_cli)
otolithworks_coverage(otolithworks_cli)
otolithworks_sanitize(otolithworks_cli)

add_executable(otolithworks src/cli/main.cpp)
target_link_libraries(otolithworks PRIVATE otolithworks::cli)
otolithworks_warnings(otolithworks)
otolithworks_coverage(otolithworks)
otolithworks_sanitize(otolithworks)

install(TARGETS otolithworks RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(TARGETS otolithworks_core EXPORT otolithworksTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/otolithworks DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES ${PROJECT_BINARY_DIR}/generated/otolithworks/version.hpp
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/otolithworks)
install(EXPORT otolithworksTargets NAMESPACE otolithworks::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/otolithworks)
install(FILES cmake/otolithworksConfig.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/otolithworks)

if(OTOLITHWORKS_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
