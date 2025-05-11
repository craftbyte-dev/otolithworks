#pragma once

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace ow {

/// One fishing trip, haul or day from a logbook: when it fished, what it was (vessel, month,
/// area, gear...), what it caught and with how much effort.
struct CpueRecord {
    int year = 0;
    /// One level for each factor the standardisation uses, in the same order as its names.
    std::vector<std::string> levels;
    double catch_weight = 0;
    double effort = 0;
};

/// A factor's effect on log catch rate, relative to its first level.
struct FactorEffect {
    std::string factor;
    std::string level;
    double coefficient = 0;
    double se = 0;
};

/// A catch rate index by year from the raw means and from the standardisation, each scaled
/// to a mean of one so the two can be compared.
struct CpueIndex {
    std::vector<int> years;
    std::vector<double> nominal;
    std::vector<double> standardised;
    /// The standard error of the standardised index on the log scale, and its CV.
    std::vector<double> se_log;
    std::vector<double> cv;
    std::vector<FactorEffect> effects;
    double sigma = 0;
    double r_squared = 0;
    std::size_t records = 0;
    /// Records left out of the lognormal model because they caught nothing.
    std::size_t zeros = 0;
    /// The share of records that caught something, by year.
    std::vector<double> positive_share;
    /// With the delta model, the chance that a record catches anything, by year; empty
    /// otherwise.
    std::vector<double> presence;
};

/// Standardises by the log-linear model log(catch / effort) = year + factors, fitted by least
/// squares, with factors coded against their first level. The index for a year is the model's
/// prediction at the first level of every factor, with the lognormal bias correction. Records
/// that caught nothing are left out and counted, unless `delta` is set: then the chance of a
/// catch in each year, from a binomial model on year, multiplies the index, as the
/// delta-lognormal model does for a fishery with many empty hauls. Throws ow::EstimateError
/// when a year or level has no positive record, or a factor is confounded with the years, and
/// ow::InputError for an effort that is not positive or levels that do not match the names.
CpueIndex standardise(std::span<const CpueRecord> records, const std::vector<std::string>& factors,
                      bool delta = false);

}  // namespace ow
