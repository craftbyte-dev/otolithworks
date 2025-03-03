#pragma once

#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace ow {

/// A straight line fitted by least squares, with what is needed to quote its uncertainty.
struct Line {
    double intercept = 0;
    double slope = 0;
    double se_intercept = 0;
    double se_slope = 0;
    /// The residual standard error, on n - 2 degrees of freedom.
    double sigma = 0;
    double r_squared = 0;
    std::size_t n = 0;
    /// The weighted mean of x and the weighted sum of squares about it.
    double mean_x = 0;
    double sxx = 0;
    double sum_weights = 0;

    double at(double x) const { return intercept + slope * x; }

    double df() const { return static_cast<double>(n) - 2; }

    /// The standard error of the fitted mean at x.
    double se_mean(double x) const;

    /// The standard error for predicting one new observation at x.
    double se_prediction(double x) const;

    /// A two sided interval for the slope at `level`, from Student's t.
    std::pair<double, double> slope_interval(double level) const;

    /// The t statistic for the slope against `value`, and its two sided p value.
    std::pair<double, double> slope_test(double value) const;

    /// The x where the line crosses `y`.
    double x_at(double y) const;
};

/// The least squares line of y on x. With weights, each point counts in proportion to its
/// weight, as when a catch curve weights each age by its own fitted catch.
/// Throws ow::EstimateError for fewer than three points or x that does not vary.
Line fit_line(std::span<const double> x, std::span<const double> y,
              std::span<const double> weights = {});

/// The residuals y - fitted.
std::vector<double> residuals(const Line& line, std::span<const double> x,
                              std::span<const double> y);

/// Pearson's correlation of two equally long samples.
double correlation(std::span<const double> x, std::span<const double> y);

}  // namespace ow
