#include "otolithworks/recruitment.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/regression.hpp"
#include "otolithworks/text.hpp"

namespace ow {

Recruitment parse_recruitment(std::string_view name) {
    auto n = text::lower(text::trim(name));
    for (char& c : n) {
        if (c == ' ' || c == '_') {
            c = '-';
        }
    }
    if (n == "beverton-holt" || n == "bh") {
        return Recruitment::beverton_holt;
    }
    if (n == "ricker") {
        return Recruitment::ricker;
    }
    if (n == "hockey-stick" || n == "hockey" || n == "segmented") {
        return Recruitment::hockey_stick;
    }
    throw InputError("unknown stock-recruitment model: " + std::string(name) +
                     " (beverton-holt, ricker or hockey-stick)");
}

std::string to_string(Recruitment r) {
    switch (r) {
        case Recruitment::beverton_holt:
            return "Beverton-Holt";
        case Recruitment::ricker:
            return "Ricker";
        case Recruitment::hockey_stick:
            return "hockey stick";
    }
    return "";
}

double StockRecruit::recruits(double s) const {
    if (s <= 0) {
        return 0;
    }
    switch (model) {
        case Recruitment::beverton_holt:
            return a * s / (1 + b * s);
        case Recruitment::ricker:
            return a * s * std::exp(-b * s);
        case Recruitment::hockey_stick:
            return a * std::min(s, b);
    }
    return 0;
}

double StockRecruit::equilibrium_recruits(double phi) const {
    if (!(phi > 0) || a * phi <= 1) {
        return 0;
    }
    switch (model) {
        case Recruitment::beverton_holt:
            return (a * phi - 1) / (b * phi);
        case Recruitment::ricker:
            return std::log(a * phi) / (b * phi);
        case Recruitment::hockey_stick:
            return a * b;
    }
    return 0;
}

double StockRecruit::equilibrium_ssb(double phi) const {
    return phi * equilibrium_recruits(phi);
}

double StockRecruit::steepness(double phi0) const {
    double r0 = equilibrium_recruits(phi0);
    if (r0 <= 0) {
        throw EstimateError("the unfished stock cannot replace itself under this relation");
    }
    return recruits(0.2 * phi0 * r0) / r0;
}

StockRecruit StockRecruit::beverton_holt_from(double h, double r0, double phi0) {
    if (!(h > 0.2 && h <= 1)) {
        throw InputError("Beverton-Holt steepness lies above 0.2 and at most 1");
    }
    if (!(r0 > 0) || !(phi0 > 0)) {
        throw InputError("unfished recruitment and spawning stock per recruit must be positive");
    }
    double s0 = r0 * phi0;
    StockRecruit sr;
    sr.model = Recruitment::beverton_holt;
    // R = a S / (1 + b S) through (S0, R0) and (0.2 S0, h R0).
    sr.a = 4 * h / (phi0 * (1 - h));
    sr.b = (5 * h - 1) / ((1 - h) * s0);
    return sr;
}

double RecruitmentFit::aic() const {
    double nn = static_cast<double>(n);
    return nn * std::log(sigma * sigma * (nn - 2) / nn) + 2 * 3;
}

double lognormal_mean_factor(double sigma) {
    return std::exp(sigma * sigma / 2);
}

RecruitmentFit fit_recruitment(std::span<const double> ssb, std::span<const double> recruits,
                               Recruitment model) {
    if (ssb.size() != recruits.size()) {
        throw std::invalid_argument("spawning stock and recruitment must be equally long");
    }
    if (ssb.size() < 3) {
        throw EstimateError("a stock-recruitment fit needs at least three years");
    }
    for (std::size_t i = 0; i < ssb.size(); ++i) {
        if (!(ssb[i] > 0) || !(recruits[i] > 0)) {
            throw InputError("year " + std::to_string(i + 1) +
                             " needs a positive spawning stock and recruitment");
        }
    }
    double s_max = *std::max_element(ssb.begin(), ssb.end());
    double s_min = *std::min_element(ssb.begin(), ssb.end());
    double r_max = *std::max_element(recruits.begin(), recruits.end());

    // Start values: the linear Ricker regression of log(R / S) on S serves both curves.
    std::vector<double> lr;
    for (std::size_t i = 0; i < ssb.size(); ++i) {
        lr.push_back(std::log(recruits[i] / ssb[i]));
    }
    double a0 = r_max / s_min;
    double b0 = 1 / s_max;
    try {
        auto line = fit_line(ssb, lr);
        a0 = std::exp(line.intercept);
        b0 = std::max(-line.slope, 1e-3 / s_max);
    } catch (const EstimateError&) {
        // Keep the rough start.
    }
    if (model == Recruitment::beverton_holt) {
        b0 = a0 / (1.2 * r_max);
    } else if (model == Recruitment::hockey_stick) {
        b0 = (s_min + s_max) / 2;
        a0 = r_max / b0;
    }

    StockRecruit trial{model, 0, 0};
    auto ss = [&](std::span<const double> p) {
        trial.a = std::exp(p[0]);
        trial.b = std::exp(p[1]);
        double t = 0;
        for (std::size_t i = 0; i < ssb.size(); ++i) {
            double e = std::log(recruits[i]) - std::log(trial.recruits(ssb[i]));
            t += e * e;
        }
        return t;
    };
    optimize::Options o;
    o.tolerance = 1e-13;
    o.restarts = 4;
    auto best = optimize::nelder_mead(ss, {std::log(a0), std::log(b0)}, {0.5, 0.5}, o);
    if (model == Recruitment::hockey_stick) {
        // The break point's objective is flat between data points; try each observed stock.
        for (double s : ssb) {
            auto at = optimize::nelder_mead(ss, {std::log(r_max / s), std::log(s)}, {0.3, 0.1}, o);
            if (at.value < best.value) {
                best = at;
            }
        }
    }

    RecruitmentFit fit;
    fit.relation = {model, std::exp(best.x[0]), std::exp(best.x[1])};
    fit.n = ssb.size();
    for (std::size_t i = 0; i < ssb.size(); ++i) {
        fit.residuals.push_back(std::log(recruits[i]) - std::log(fit.relation.recruits(ssb[i])));
    }
    fit.sigma = std::sqrt(best.value / (static_cast<double>(fit.n) - 2));
    fit.flat = model == Recruitment::beverton_holt && fit.relation.b * s_min > 20;
    double num = 0;
    double den = 0;
    for (std::size_t i = 0; i < fit.residuals.size(); ++i) {
        den += fit.residuals[i] * fit.residuals[i];
        if (i > 0) {
            num += fit.residuals[i] * fit.residuals[i - 1];
        }
    }
    fit.rho = den > 0 ? num / den : 0;
    return fit;
}

}  // namespace ow
