include(FetchContent)

FetchContent_Declare(Catch2
  URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.8.0.tar.gz
  URL_HASH SHA256=1ab2de20460d4641553addfdfe6acd4109d871d5531f8f519a52ea4926303087
  SYSTEM)
FetchContent_MakeAvailable(Catch2)

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)

add_executable(otolithworks_tests
  age_length_key_test.cpp
  age_matrix_test.cpp
  age_reading_test.cpp
  back_calculation_test.cpp
  baranov_test.cpp
  catch_curve_test.cpp
  cli_assessment_test.cpp
  cli_biology_test.cpp
  cli_length_test.cpp
  cli_test.cpp
  cli_yield_test.cpp
  consistency_test.cpp
  cpue_test.cpp
  depletion_test.cpp
  equilibrium_test.cpp
  examples_test.cpp
  forecast_test.cpp
  growth_compare_test.cpp
  growth_fit_test.cpp
  growth_test.cpp
  ini_test.cpp
  json_test.cpp
  length_based_test.cpp
  length_frequency_test.cpp
  length_weight_test.cpp
  mark_recapture_test.cpp
  matrix_test.cpp
  natural_mortality_test.cpp
  ogive_test.cpp
  optimize_test.cpp
  per_recruit_test.cpp
  production_fit_test.cpp
  production_test.cpp
  projection_test.cpp
  properties_test.cpp
  random_test.cpp
  readme_test.cpp
  recruitment_test.cpp
  reference_points_test.cpp
  regression_test.cpp
  retrospective_test.cpp
  sheet_test.cpp
  simulate_test.cpp
  stats_test.cpp
  stock_test.cpp
  survey_test.cpp
  table_test.cpp
  tagging_test.cpp
  text_test.cpp
  tuning_test.cpp
  units_test.cpp
  vpa_test.cpp)
target_link_libraries(otolithworks_tests PRIVATE otolithworks::cli Catch2::Catch2WithMain)
target_include_directories(otolithworks_tests PRIVATE ${PROJECT_SOURCE_DIR}/src/cli)
target_compile_definitions(otolithworks_tests PRIVATE
  OTOLITHWORKS_EXAMPLES="${PROJECT_SOURCE_DIR}/examples")
otolithworks_warnings(otolithworks_tests)
otolithworks_coverage(otolithworks_tests)
otolithworks_sanitize(otolithworks_tests)

catch_discover_tests(otolithworks_tests)
