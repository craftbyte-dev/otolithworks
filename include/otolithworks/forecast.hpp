#pragma once

#include <string>
#include <vector>

#include "otolithworks/per_recruit.hpp"

namespace ow {

/// What a short-term forecast starts from, as the last year of an assessment leaves it.
struct ForecastSetup {
    /// Weights, maturity and M by age; its selectivity is replaced by `selectivity`.
    AgeSchedule schedule;
    /// Numbers at age at the start of the intermediate year (the year after the assessment).
    std::vector<double> start;
    /// Recruitment assumed in each forecast year, usually a recent geometric mean.
    double recruits = 0;
    /// F at age in recent years relative to F-bar, which the forecast fishes with.
    std::vector<double> selectivity;
    /// F-bar in the intermediate year, usually the mean of the last three years.
    double f_status_quo = 0;
    int fbar_from = 0;
    int fbar_to = 0;
};

/// One row of a catch options table.
struct CatchOption {
    std::string basis;
    double f = 0;
    double catch_weight = 0;
    /// SSB at spawning in the advice year, and at the start of the year after.
    double ssb_advice_year = 0;
    double ssb_after = 0;
    double ssb_change = 0;
};

/// The forecast's intermediate year and the catch options for the advice year.
struct Forecast {
    double intermediate_catch = 0;
    double ssb_intermediate = 0;
    double ssb_advice_year = 0;
    std::vector<CatchOption> options;
};

/// A named F for the options table.
struct NamedF {
    std::string basis;
    double f = 0;
};

/// Fishes the intermediate year at status quo F, then each option in the advice year. The
/// options are the multipliers of status quo F given and the named Fs. Throws ow::InputError
/// when the starting numbers or selectivity do not match the schedule's ages.
Forecast short_term_forecast(const ForecastSetup& setup, const std::vector<double>& multipliers,
                             const std::vector<NamedF>& named = {});

}  // namespace ow
