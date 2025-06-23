#pragma once

#include <cstddef>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace ow {

/// One tow of a research survey: the stratum it fell in, what it caught, and the area its net
/// swept when that was measured.
struct Tow {
    std::string stratum;
    double catch_value = 0;
    std::optional<double> swept;
};

/// A stratum's share of the survey.
struct StratumResult {
    std::string name;
    double area = 0;
    std::size_t tows = 0;
    double mean = 0;
    double variance = 0;
};

/// The stratified random estimate of a survey: the mean catch (or density, when swept areas
/// are given) per tow over the survey area, weighting each stratum by its area.
struct StratifiedMean {
    std::vector<StratumResult> strata;
    double mean = 0;
    double se = 0;
    /// Satterthwaite's effective degrees of freedom for the interval.
    double df = 0;

    double cv() const { return mean > 0 ? se / mean : 0; }
    std::pair<double, double> interval(double level) const;

    /// The total over the survey area: the mean density times the total area, divided by the
    /// gear's catchability (1 when everything in the swept path is caught).
    double total(double catchability = 1) const;
};

/// With `delta`, each stratum's mean and variance are Pennington's delta-distribution ones.
/// Throws ow::InputError for a tow in a stratum with no area, a stratum area that is not
/// positive or a swept area missing on some tows but not others, and ow::EstimateError for a
/// stratum with fewer than two tows, whose variance is unknown.
StratifiedMean stratified_mean(std::span<const Tow> tows,
                               const std::map<std::string, double>& areas, bool delta = false);

/// Pennington's (1983) estimate of the mean of catches that are often zero and lognormal when
/// not, with its variance: more efficient than the plain mean for such catches, which trawl
/// surveys of patchy species give.
struct DeltaMean {
    double mean = 0;
    double variance = 0;
};
DeltaMean pennington(std::span<const double> values);

/// How a fixed number of tows is best shared among the strata: in proportion to area, or
/// Neyman's allocation in proportion to area times standard deviation, which minimises the
/// variance of the stratified mean. At least two tows go to every stratum.
std::map<std::string, int> allocate(const StratifiedMean& last, int tows, bool neyman = true);

}  // namespace ow
