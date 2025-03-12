#include "otolithworks/growth.hpp"

#include <cmath>

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow {

GrowthModel parse_growth_model(std::string_view name) {
    auto n = text::lower(text::trim(name));
    if (n == "von bertalanffy" || n == "von_bertalanffy" || n == "vb" || n == "vbgf") {
        return GrowthModel::von_bertalanffy;
    }
    if (n == "gompertz") {
        return GrowthModel::gompertz;
    }
    if (n == "logistic") {
        return GrowthModel::logistic;
    }
    throw InputError("unknown growth model: " + std::string(name) +
                     " (von bertalanffy, gompertz or logistic)");
}

std::string to_string(GrowthModel m) {
    switch (m) {
        case GrowthModel::von_bertalanffy:
            return "von Bertalanffy";
        case GrowthModel::gompertz:
            return "Gompertz";
        case GrowthModel::logistic:
            return "logistic";
    }
    return "";
}

double Growth::length(double a) const {
    double x = k * (a - t0);
    switch (model) {
        case GrowthModel::von_bertalanffy:
            return linf * (1 - std::exp(-x));
        case GrowthModel::gompertz:
            return linf * std::exp(-std::exp(-x));
        case GrowthModel::logistic:
            return linf / (1 + std::exp(-x));
    }
    return 0;
}

double Growth::age(double l) const {
    if (!(l < linf)) {
        throw EstimateError("a length of " + text::format(l, 2) +
                            " is never reached by a curve with Linf " + text::format(linf, 2));
    }
    switch (model) {
        case GrowthModel::von_bertalanffy:
            return t0 - std::log(1 - l / linf) / k;
        case GrowthModel::gompertz:
            if (!(l > 0)) {
                break;
            }
            return t0 - std::log(-std::log(l / linf)) / k;
        case GrowthModel::logistic:
            if (!(l > 0)) {
                break;
            }
            return t0 - std::log(linf / l - 1) / k;
    }
    throw EstimateError("a sigmoid growth curve has no age for a length of zero or less");
}

double Growth::rate(double a) const {
    double x = k * (a - t0);
    switch (model) {
        case GrowthModel::von_bertalanffy:
            return linf * k * std::exp(-x);
        case GrowthModel::gompertz:
            return length(a) * k * std::exp(-x);
        case GrowthModel::logistic: {
            double e = std::exp(-x);
            return linf * k * e / ((1 + e) * (1 + e));
        }
    }
    return 0;
}

double Growth::increment(double l, double years) const {
    if (model == GrowthModel::von_bertalanffy) {
        // Fabens: the increment depends only on the length now, not on the fish's age.
        return (linf - l) * (1 - std::exp(-k * years));
    }
    return length(age(l) + years) - l;
}

double growth_performance(double linf_cm, double k) {
    return std::log10(k) + 2 * std::log10(linf_cm);
}

double longevity(const Growth& g) {
    return g.t0 + 3 / g.k;
}

}  // namespace ow
