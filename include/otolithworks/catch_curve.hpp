#pragma once

#include <optional>
#include <span>
#include <utility>

#include "otolithworks/regression.hpp"

namespace ow {

/// The ages on a catch curve's descending limb: from the first age fully selected to the
/// last age with fish in the catch.
struct Limb {
    int first = 0;
    int last = 0;
};

/// The age with the largest catch, where the descending limb usually starts. Throws
/// ow::EstimateError when the catch is empty.
int peak_age(std::span<const int> ages, std::span<const double> catches);

/// The limb from `first` (the peak when not given) to `last` (the oldest age with a catch when
/// not given).
Limb descending_limb(std::span<const int> ages, std::span<const double> catches,
                     std::optional<int> first = std::nullopt,
                     std::optional<int> last = std::nullopt);

/// Total mortality Z from the slope of log catch on age.
struct CatchCurve {
    double z = 0;
    double se_z = 0;
    Limb limb;
    Line line;

    std::pair<double, double> interval(double level) const;
};

/// The linear catch curve over a limb. With `weighted`, each age counts by its predicted log
/// catch from a first unweighted fit (Maceina and Bettoli), so the sparse old ages pull less.
/// Ages with no catch inside the limb are left out, since their logarithm does not exist.
/// Throws ow::EstimateError when fewer than three ages with fish remain.
CatchCurve catch_curve(std::span<const int> ages, std::span<const double> catches, Limb limb,
                       bool weighted = false);

/// Chapman and Robson's estimator of survival over a limb, with Smith et al.'s (2012) bias
/// correction of Z and its standard error inflated for overdispersion.
struct ChapmanRobson {
    double survival = 0;
    double z = 0;
    double se_z = 0;
    /// The variance inflation factor: the chi-square of the fit over its degrees of freedom,
    /// taken as 1 when the catch is no more variable than the model expects.
    double c_hat = 1;
    Limb limb;
    double fish = 0;
};

ChapmanRobson chapman_robson(std::span<const int> ages, std::span<const double> catches, Limb limb);

}  // namespace ow
