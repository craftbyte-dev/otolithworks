#pragma once

#include <cstddef>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "otolithworks/regression.hpp"

namespace ow {

/// The allometric relationship W = a L^b, fitted by least squares on natural logs, in whatever
/// units the lengths and weights were measured in.
struct LengthWeight {
    double a = 0;
    double b = 0;
    /// The line ln W = ln a + b ln L the parameters come from.
    Line line;

    /// Sprugel's correction exp(sigma^2 / 2): back transforming the log fit predicts the median
    /// weight at a length, and the mean is higher by this factor.
    double correction() const;

    /// The mean weight at a length, with the bias correction unless asked not to.
    double weight(double length, bool corrected = true) const;

    /// The length whose median weight is `weight`.
    double length(double weight) const;

    std::pair<double, double> b_interval(double level) const { return line.slope_interval(level); }

    /// Student's t test of b against 3, the exponent of a fish that keeps its shape as it grows,
    /// and its two sided p value.
    std::pair<double, double> isometry_test() const { return line.slope_test(3); }
};

/// Fits W = a L^b. Throws ow::EstimateError for fewer than three fish and ow::InputError for
/// a length or weight that is not positive.
LengthWeight fit_length_weight(std::span<const double> lengths, std::span<const double> weights);

/// How a fish's shape changes as it grows, judged from the isometry test at `alpha`.
enum class Allometry { isometric, positive, negative };
Allometry allometry(const LengthWeight& lw, double alpha = 0.05);
const char* to_string(Allometry a);

/// The fish whose log weight lies more than `limit` residual standard errors from the fit:
/// weights recorded in the wrong unit, lengths with a slipped digit, a gravid female.
std::vector<std::size_t> outliers(const LengthWeight& lw, std::span<const double> lengths,
                                  std::span<const double> weights, double limit = 3);

/// Fulton's condition factor K = 100 W / L^3 with W in grams and L in centimetres.
double fulton_k(double length_cm, double weight_g);

/// A published standard weight equation, log10 Ws = intercept + slope log10 L, with Ws in grams
/// and L in millimetres as Murphy and Willis's equations are written.
struct StandardWeight {
    double intercept = 0;
    double slope = 0;
    double at(double length_mm) const;
};

/// Relative weight Wr = 100 W / Ws.
double relative_weight(const StandardWeight& standard, double length_mm, double weight_g);

/// Le Cren's relative condition Kn = W / (a L^b) against the population's own fit, which is 1
/// for a fish of the expected (median) weight.
double relative_condition(const LengthWeight& lw, double length, double weight);

/// Fish of one group for a comparison of length weight relationships.
struct WeighedGroup {
    std::string name;
    std::vector<double> lengths;
    std::vector<double> weights;
};

/// An analysis of covariance of log weight on log length across groups: whether the exponents
/// differ, and if not, whether the lines differ in level.
struct LengthWeightComparison {
    std::vector<LengthWeight> fits;
    /// The exponent shared when every group is given the same slope.
    double common_b = 0;
    double f_slopes = 0;
    double p_slopes = 1;
    double f_levels = 0;
    double p_levels = 1;
    int df_groups = 0;
    std::size_t n = 0;
};

/// Throws ow::EstimateError with fewer than two groups or a group that cannot be fitted.
LengthWeightComparison compare_length_weight(std::span<const WeighedGroup> groups);

}  // namespace ow
