#include "otolithworks/length_weight.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

double LengthWeight::correction() const {
    return std::exp(line.sigma * line.sigma / 2);
}

double LengthWeight::weight(double length, bool corrected) const {
    double median = a * std::pow(length, b);
    return corrected ? median * correction() : median;
}

double LengthWeight::length(double weight) const {
    return std::pow(weight / a, 1 / b);
}

LengthWeight fit_length_weight(std::span<const double> lengths, std::span<const double> weights) {
    if (lengths.size() != weights.size()) {
        throw std::invalid_argument("lengths and weights must be equally long");
    }
    std::vector<double> x;
    std::vector<double> y;
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        if (!(lengths[i] > 0) || !(weights[i] > 0)) {
            throw InputError("fish " + std::to_string(i + 1) +
                             " needs a positive length and weight for a log fit");
        }
        x.push_back(std::log(lengths[i]));
        y.push_back(std::log(weights[i]));
    }
    LengthWeight lw;
    lw.line = fit_line(x, y);
    lw.a = std::exp(lw.line.intercept);
    lw.b = lw.line.slope;
    return lw;
}

Allometry allometry(const LengthWeight& lw, double alpha) {
    auto [t, p] = lw.isometry_test();
    if (p >= alpha) {
        return Allometry::isometric;
    }
    return t > 0 ? Allometry::positive : Allometry::negative;
}

const char* to_string(Allometry a) {
    switch (a) {
        case Allometry::isometric:
            return "isometric";
        case Allometry::positive:
            return "positive allometric";
        case Allometry::negative:
            return "negative allometric";
    }
    return "";
}

std::vector<std::size_t> outliers(const LengthWeight& lw, std::span<const double> lengths,
                                  std::span<const double> weights, double limit) {
    std::vector<std::size_t> out;
    if (lw.line.sigma <= 0) {
        return out;
    }
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        double x = std::log(lengths[i]);
        double e = std::log(weights[i]) - lw.line.at(x);
        if (std::fabs(e) > limit * lw.line.se_prediction(x)) {
            out.push_back(i);
        }
    }
    return out;
}

double fulton_k(double length_cm, double weight_g) {
    if (!(length_cm > 0)) {
        throw std::invalid_argument("a condition factor needs a positive length");
    }
    return 100 * weight_g / (length_cm * length_cm * length_cm);
}

double StandardWeight::at(double length_mm) const {
    return std::pow(10.0, intercept + slope * std::log10(length_mm));
}

double relative_weight(const StandardWeight& standard, double length_mm, double weight_g) {
    return 100 * weight_g / standard.at(length_mm);
}

double relative_condition(const LengthWeight& lw, double length, double weight) {
    return weight / lw.weight(length, false);
}

LengthWeightComparison compare_length_weight(std::span<const WeighedGroup> groups) {
    if (groups.size() < 2) {
        throw EstimateError("a comparison needs two or more groups");
    }
    LengthWeightComparison c;
    std::size_t k = groups.size();
    // Within each group: sums of squares and products of the logs about the group's means.
    double sxx = 0;
    double sxy = 0;
    double rss_separate = 0;
    std::vector<double> all_x;
    std::vector<double> all_y;
    for (const auto& g : groups) {
        LengthWeight lw;
        try {
            lw = fit_length_weight(g.lengths, g.weights);
        } catch (const EstimateError& e) {
            throw EstimateError("group " + g.name + ": " + e.what());
        }
        c.fits.push_back(lw);
        double sigma = lw.line.sigma;
        rss_separate += sigma * sigma * lw.line.df();
        double mx = lw.line.mean_x;
        double my = 0;
        for (double w : g.weights) {
            my += std::log(w) / static_cast<double>(g.weights.size());
        }
        for (std::size_t i = 0; i < g.lengths.size(); ++i) {
            double x = std::log(g.lengths[i]);
            double y = std::log(g.weights[i]);
            sxx += (x - mx) * (x - mx);
            sxy += (x - mx) * (y - my);
            all_x.push_back(x);
            all_y.push_back(y);
        }
    }
    c.n = all_x.size();
    c.common_b = sxy / sxx;
    // With a common slope each group keeps its own level.
    double rss_common_slope = 0;
    std::size_t at = 0;
    for (std::size_t g = 0; g < k; ++g) {
        double mx = c.fits[g].line.mean_x;
        std::size_t n = groups[g].lengths.size();
        double my = 0;
        for (std::size_t i = 0; i < n; ++i) {
            my += all_y[at + i] / static_cast<double>(n);
        }
        for (std::size_t i = 0; i < n; ++i) {
            double e = all_y[at + i] - my - c.common_b * (all_x[at + i] - mx);
            rss_common_slope += e * e;
        }
        at += n;
    }
    auto one = fit_line(all_x, all_y);
    double rss_one = one.sigma * one.sigma * one.df();
    double kk = static_cast<double>(k);
    double nn = static_cast<double>(c.n);
    c.df_groups = static_cast<int>(k) - 1;
    double df_separate = nn - 2 * kk;
    double df_common = nn - kk - 1;
    c.f_slopes = ((rss_common_slope - rss_separate) / (kk - 1)) / (rss_separate / df_separate);
    c.p_slopes = stats::f_sf(c.f_slopes, kk - 1, df_separate);
    c.f_levels = ((rss_one - rss_common_slope) / (kk - 1)) / (rss_common_slope / df_common);
    c.p_levels = stats::f_sf(c.f_levels, kk - 1, df_common);
    return c;
}

}  // namespace ow
