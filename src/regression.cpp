#include "otolithworks/regression.hpp"

#include <cmath>
#include <stdexcept>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

double Line::se_mean(double x) const {
    double d = x - mean_x;
    return sigma * std::sqrt(1 / sum_weights + d * d / sxx);
}

double Line::se_prediction(double x) const {
    double d = x - mean_x;
    return sigma * std::sqrt(1 + 1 / sum_weights + d * d / sxx);
}

std::pair<double, double> Line::slope_interval(double level) const {
    double h = stats::two_sided(level, df()) * se_slope;
    return {slope - h, slope + h};
}

std::pair<double, double> Line::slope_test(double value) const {
    double t = (slope - value) / se_slope;
    double p = 2 * (1 - stats::t_cdf(std::fabs(t), df()));
    return {t, p};
}

double Line::x_at(double y) const {
    if (slope == 0) {
        throw EstimateError("a flat line never crosses another level");
    }
    return (y - intercept) / slope;
}

Line fit_line(std::span<const double> x, std::span<const double> y,
              std::span<const double> weights) {
    if (x.size() != y.size() || (!weights.empty() && weights.size() != x.size())) {
        throw std::invalid_argument("x, y and weights must be equally long");
    }
    if (x.size() < 3) {
        throw EstimateError("a line needs at least three points to judge its fit");
    }
    auto w = [&](std::size_t i) { return weights.empty() ? 1.0 : weights[i]; };
    double sw = 0;
    double swx = 0;
    double swy = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (w(i) < 0) {
            throw std::invalid_argument("weights cannot be negative");
        }
        sw += w(i);
        swx += w(i) * x[i];
        swy += w(i) * y[i];
    }
    if (sw <= 0) {
        throw EstimateError("every weight is zero");
    }
    double mx = swx / sw;
    double my = swy / sw;
    double sxx = 0;
    double sxy = 0;
    double syy = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        double dx = x[i] - mx;
        double dy = y[i] - my;
        sxx += w(i) * dx * dx;
        sxy += w(i) * dx * dy;
        syy += w(i) * dy * dy;
    }
    if (sxx <= 1e-300) {
        throw EstimateError("x does not vary, so no slope can be fitted");
    }
    Line l;
    l.n = x.size();
    l.slope = sxy / sxx;
    l.intercept = my - l.slope * mx;
    l.mean_x = mx;
    l.sxx = sxx;
    // With weights that are not frequencies, the sum of weights stands in for n in the standard
    // error of the mean, scaled so that unit weights give the textbook formula.
    l.sum_weights = weights.empty() ? static_cast<double>(x.size()) : sw;
    double rss = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        double e = y[i] - l.at(x[i]);
        rss += w(i) * e * e;
    }
    l.sigma = std::sqrt(rss / l.df());
    l.r_squared = syy > 0 ? 1 - rss / syy : 1;
    l.se_slope = l.sigma / std::sqrt(sxx);
    l.se_intercept = l.sigma * std::sqrt(1 / l.sum_weights + mx * mx / sxx);
    return l;
}

std::vector<double> residuals(const Line& line, std::span<const double> x,
                              std::span<const double> y) {
    std::vector<double> out;
    out.reserve(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        out.push_back(y[i] - line.at(x[i]));
    }
    return out;
}

double correlation(std::span<const double> x, std::span<const double> y) {
    if (x.size() != y.size() || x.size() < 2) {
        throw EstimateError("a correlation needs two equally long samples of two or more");
    }
    double mx = stats::mean(x);
    double my = stats::mean(y);
    double sxy = 0;
    double sxx = 0;
    double syy = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
        syy += (y[i] - my) * (y[i] - my);
    }
    if (sxx == 0 || syy == 0) {
        throw EstimateError("a sample that does not vary has no correlation");
    }
    return sxy / std::sqrt(sxx * syy);
}

}  // namespace ow
