#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "otolithworks/growth.hpp"
#include "otolithworks/matrix.hpp"
#include "otolithworks/regression.hpp"

namespace ow {

/// A growth curve fitted to individual lengths at age by nonlinear least squares.
struct GrowthFit {
    Growth growth;
    /// Standard errors of Linf, k and t0, from the Jacobian at the fit.
    std::array<double, 3> se{};
    /// The covariance of (Linf, k, t0).
    Matrix covariance;
    double rss = 0;
    double sigma = 0;
    std::size_t n = 0;

    /// Akaike's criterion with the residual variance counted as a fourth parameter, for
    /// choosing between curves fitted to the same fish.
    double aic() const;

    /// Two sided intervals on Linf, k and t0 from Student's t on n - 3 degrees of freedom.
    std::array<std::pair<double, double>, 3> intervals(double level) const;

    /// The correlation between two of the parameters (0 Linf, 1 k, 2 t0). Linf and K are
    /// usually close to -0.9, which is why a fit with few old fish is so loose.
    double correlation(std::size_t i, std::size_t j) const;
};

/// The Ford-Walford plot of mean length at age t+1 against age t, whose line gives
/// K = -ln(slope) and Linf = intercept / (1 - slope).
struct Walford {
    double linf = 0;
    double k = 0;
    Line line;
};

/// Ford-Walford estimates from mean lengths at consecutive whole ages. Throws
/// ow::EstimateError with fewer than three consecutive pairs or a slope outside (0, 1).
Walford ford_walford(std::span<const int> ages, std::span<const double> mean_lengths);

/// Mean length at each whole age (ages are rounded down), in order of age, as the start values
/// and the summary tables need them.
struct MeanAtAge {
    int age = 0;
    std::size_t n = 0;
    /// The mean of the ages themselves, which is where the fitted curve should be read.
    double mean_age = 0;
    double mean = 0;
    double sd = 0;
};
std::vector<MeanAtAge> mean_length_at_age(std::span<const double> ages,
                                          std::span<const double> lengths);

/// Fits `model` to fish of known age and length. Without a start the fit begins from a
/// Ford-Walford estimate where one can be made and from the size of the largest fish where it
/// cannot. Throws ow::EstimateError for fewer than four fish or fewer than three ages.
GrowthFit fit_growth(std::span<const double> ages, std::span<const double> lengths,
                     GrowthModel model = GrowthModel::von_bertalanffy,
                     std::optional<Growth> start = std::nullopt);

/// Percentile intervals on the growth parameters from refitting the curve to resamples of the
/// fish, which do not lean on the curvature of the fit as the standard errors do and so stay
/// honest when there are few old fish.
struct GrowthBootstrap {
    std::array<std::pair<double, double>, 3> intervals;
    std::array<double, 3> medians{};
    int replicates = 0;
    /// Resamples whose fit failed, as one with too few ages can.
    int failed = 0;
};

GrowthBootstrap bootstrap_growth(std::span<const double> ages, std::span<const double> lengths,
                                 GrowthModel model, int replicates, double level,
                                 std::uint64_t seed);

}  // namespace ow
