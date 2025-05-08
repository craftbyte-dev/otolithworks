#include "otolithworks/production_fit.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"

namespace ow {

namespace {

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

double logistic(double x) {
    return 1 / (1 + std::exp(-x));
}

}  // namespace

double ProductionFit::aic(int parameters) const {
    double nn = static_cast<double>(n);
    double rss = sigma * sigma * (nn - static_cast<double>(parameters));
    return nn * std::log(rss / nn) + 2 * (parameters + 1);
}

std::vector<double> ProductionFit::b_ratio() const {
    std::vector<double> out;
    for (std::size_t i = 0; i + 1 < biomass.size(); ++i) {
        out.push_back(biomass[i] / model.b_msy());
    }
    return out;
}

std::vector<double> ProductionFit::f_ratio(std::span<const double> catches) const {
    std::vector<double> out;
    for (std::size_t i = 0; i < catches.size(); ++i) {
        out.push_back(catches[i] / biomass[i] / model.f_msy());
    }
    return out;
}

ProductionFit fit_production(std::span<const double> catches, std::span<const double> index,
                             const ProductionOptions& o) {
    if (index.size() != catches.size()) {
        throw InputError("the index must have a value, or a gap, for every year of catch");
    }
    std::size_t years = 0;
    for (double v : index) {
        if (std::isnan(v)) {
            continue;
        }
        if (!(v > 0)) {
            throw InputError("an index of abundance must be positive");
        }
        ++years;
    }
    if (years < 4) {
        throw EstimateError("a production model needs an index in at least four years");
    }
    if (o.depletion && !(*o.depletion > 0 && *o.depletion <= 1.5)) {
        throw InputError("the starting depletion is a share of K, above 0 and at most 1.5");
    }
    double biggest = *std::max_element(catches.begin(), catches.end());
    if (!(biggest > 0)) {
        throw EstimateError("a production model needs some catch to learn from");
    }

    ProductionModel trial{o.model, 0, 0, o.shape};
    auto unpack = [&](std::span<const double> p, double& depletion) {
        trial.r = std::exp(p[0]);
        trial.k = std::exp(p[1]);
        depletion = o.depletion ? *o.depletion : logistic(p[2]) * 1.2;
    };
    // q has a closed form for each trial: the mean log ratio of index to biomass.
    auto score = [&](std::span<const double> p, double* q_out, std::vector<double>* b_out,
                     int* crashed) {
        double depletion = 1;
        unpack(p, depletion);
        int crashes = 0;
        auto b = trial.project(depletion * trial.k, catches, &crashes);
        double sum = 0;
        for (std::size_t i = 0; i < index.size(); ++i) {
            if (!std::isnan(index[i])) {
                sum += std::log(index[i] / b[i]);
            }
        }
        double lq = sum / static_cast<double>(years);
        double ss = 0;
        for (std::size_t i = 0; i < index.size(); ++i) {
            if (!std::isnan(index[i])) {
                double e = std::log(index[i]) - lq - std::log(b[i]);
                ss += e * e;
            }
        }
        // Crashing the stock to its floor fits nothing real; make the search avoid it.
        ss += 10.0 * crashes;
        if (q_out) {
            *q_out = std::exp(lq);
        }
        if (b_out) {
            *b_out = std::move(b);
        }
        if (crashed) {
            *crashed = crashes;
        }
        return ss;
    };
    auto objective = [&](std::span<const double> p) { return score(p, nullptr, nullptr, nullptr); };

    optimize::Options opt;
    opt.tolerance = 1e-12;
    opt.restarts = 3;
    optimize::Minimum best;
    best.value = std::numeric_limits<double>::infinity();
    for (double r : {0.15, 0.4, 0.9}) {
        for (double k : {4.0, 10.0, 30.0}) {
            std::vector<double> start{std::log(r), std::log(k * biggest)};
            std::vector<double> step{0.4, 0.6};
            if (!o.depletion) {
                start.push_back(1.5);
                step.push_back(0.5);
            }
            auto m = optimize::nelder_mead(objective, start, step, opt);
            if (m.value < best.value) {
                best = m;
            }
        }
    }

    ProductionFit fit;
    double depletion = 1;
    unpack(best.x, depletion);
    fit.model = trial;
    fit.depletion = depletion;
    double ss = score(best.x, &fit.q, &fit.biomass, &fit.crashed);
    fit.n = years;
    int k = 2 + (o.depletion ? 0 : 1) + 1;
    double df = static_cast<double>(years) - static_cast<double>(k);
    fit.sigma = std::sqrt(std::max(ss - 10.0 * fit.crashed, 0.0) / std::max(df, 1.0));
    for (std::size_t i = 0; i < index.size(); ++i) {
        fit.residuals.push_back(
            std::isnan(index[i]) ? nan : std::log(index[i]) - std::log(fit.q * fit.biomass[i]));
    }
    return fit;
}

}  // namespace ow
