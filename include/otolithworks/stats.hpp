#pragma once

#include <span>
#include <vector>

/// Descriptive statistics and the distributions the estimators quote their limits from.
namespace ow::stats {

double sum(std::span<const double> x);
double mean(std::span<const double> x);

/// The sample variance, with n - 1 in the denominator. Needs two values.
double variance(std::span<const double> x);
double sd(std::span<const double> x);

/// The coefficient of variation, sd over mean.
double cv(std::span<const double> x);

/// A quantile by linear interpolation between order statistics (Hyndman and Fan type 7, the
/// default of R and of most spreadsheets). `p` runs from 0 to 1.
double quantile(std::span<const double> x, double p);
double median(std::span<const double> x);

/// The standard normal distribution.
double normal_cdf(double z);
/// Acklam's rational approximation refined by one Halley step; good to about 1e-15.
double normal_quantile(double p);

/// The regularized incomplete beta function I_x(a, b), by its continued fraction.
double incomplete_beta(double a, double b, double x);

/// The regularized lower incomplete gamma function P(a, x).
double incomplete_gamma(double a, double x);

/// Student's t with `df` degrees of freedom.
double t_cdf(double t, double df);
double t_quantile(double p, double df);

/// The upper tail of the chi-square distribution, the p value of a statistic.
double chi_square_sf(double x, double df);

/// The upper tail of the F distribution with d1 and d2 degrees of freedom.
double f_sf(double f, double d1, double d2);

/// The x below which a chi-square variable with `df` degrees of freedom falls with
/// probability p, as the Poisson limits on a count need it.
double chi_square_quantile(double p, double df);

/// The multiplier for a two sided interval at `level`, such as 0.95: Student's t when `df` is
/// given, otherwise the normal.
double two_sided(double level, double df = 0);

}  // namespace ow::stats
