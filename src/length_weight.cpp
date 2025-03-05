#include "otolithworks/length_weight.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "otolithworks/error.hpp"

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

}  // namespace ow
