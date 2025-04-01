#pragma once

#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "otolithworks/matrix.hpp"

namespace ow {

/// A binomial generalised linear model with a logit link, fitted by iteratively reweighted
/// least squares.
struct BinomialFit {
    std::vector<double> coefficients;
    Matrix covariance;
    double deviance = 0;
    double null_deviance = 0;
    int iterations = 0;
};

/// Fits logit(p) = X b to `successes` out of `trials` in each row of the design. Throws
/// ow::EstimateError when the fit separates the data completely (a maturity ogive with
/// every small fish immature and every large one mature has no finite slope) or does not
/// converge.
BinomialFit fit_binomial(const Matrix& design, std::span<const double> successes,
                         std::span<const double> trials);

/// A logistic ogive, logit(p) = a + b x: the share of fish mature at a length or age, or the
/// share of fish of a length that a gear retains.
struct Ogive {
    double a = 0;
    double b = 0;
    Matrix covariance;
    double deviance = 0;
    std::size_t groups = 0;

    /// The ogive from its 50% and 95% points, as a stock file gives a selectivity.
    static Ogive from_points(double x50, double x95);

    double at(double x) const;

    /// The x where the ogive reaches p.
    double x_at(double p) const;
    double x50() const { return x_at(0.5); }
    double x95() const { return x_at(0.95); }

    /// The standard error of x50 by the delta method.
    double se_x50() const;

    /// A two sided interval on x50 from the normal.
    std::pair<double, double> x50_interval(double level) const;
};

/// Fits an ogive to fish grouped by length or age: `mature[i]` of `fish[i]` at `x[i]`.
Ogive fit_ogive(std::span<const double> x, std::span<const double> mature,
                std::span<const double> fish);

/// Fits an ogive to individual fish, each mature (1) or not (0).
Ogive fit_ogive(std::span<const double> x, std::span<const int> mature);

}  // namespace ow
