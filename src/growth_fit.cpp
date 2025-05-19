#include "otolithworks/growth_fit.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/random.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

double GrowthFit::aic() const {
    double nn = static_cast<double>(n);
    return nn * std::log(rss / nn) + 2 * 4;
}

std::array<std::pair<double, double>, 3> GrowthFit::intervals(double level) const {
    double t = stats::two_sided(level, static_cast<double>(n) - 3);
    std::array<double, 3> p{growth.linf, growth.k, growth.t0};
    std::array<std::pair<double, double>, 3> out;
    for (std::size_t i = 0; i < 3; ++i) {
        out[i] = {p[i] - t * se[i], p[i] + t * se[i]};
    }
    return out;
}

double GrowthFit::correlation(std::size_t i, std::size_t j) const {
    return covariance(i, j) / std::sqrt(covariance(i, i) * covariance(j, j));
}

Walford ford_walford(std::span<const int> ages, std::span<const double> mean_lengths) {
    if (ages.size() != mean_lengths.size()) {
        throw std::invalid_argument("ages and mean lengths must be equally long");
    }
    std::vector<double> now;
    std::vector<double> next;
    for (std::size_t i = 0; i + 1 < ages.size(); ++i) {
        if (ages[i + 1] == ages[i] + 1) {
            now.push_back(mean_lengths[i]);
            next.push_back(mean_lengths[i + 1]);
        }
    }
    if (now.size() < 3) {
        throw EstimateError("a Ford-Walford plot needs three pairs of consecutive ages");
    }
    Walford w;
    w.line = fit_line(now, next);
    double b = w.line.slope;
    if (!(b > 0 && b < 1)) {
        throw EstimateError(
            "the Ford-Walford slope is not between 0 and 1, so the fish are "
            "not slowing in their growth");
    }
    w.k = -std::log(b);
    w.linf = w.line.intercept / (1 - b);
    return w;
}

std::vector<MeanAtAge> mean_length_at_age(std::span<const double> ages,
                                          std::span<const double> lengths) {
    if (ages.size() != lengths.size()) {
        throw std::invalid_argument("ages and lengths must be equally long");
    }
    std::map<int, std::vector<double>> by;
    std::map<int, double> age_sum;
    for (std::size_t i = 0; i < ages.size(); ++i) {
        int whole = static_cast<int>(std::floor(ages[i]));
        by[whole].push_back(lengths[i]);
        age_sum[whole] += ages[i];
    }
    std::vector<MeanAtAge> out;
    for (const auto& [age, ls] : by) {
        MeanAtAge m;
        m.age = age;
        m.n = ls.size();
        m.mean_age = age_sum[age] / static_cast<double>(ls.size());
        m.mean = stats::mean(ls);
        m.sd = ls.size() > 1 ? stats::sd(ls) : 0;
        out.push_back(m);
    }
    return out;
}

namespace {

Growth start_values(std::span<const double> ages, std::span<const double> lengths,
                    GrowthModel model) {
    double longest = *std::max_element(lengths.begin(), lengths.end());
    auto means = mean_length_at_age(ages, lengths);
    Growth g{model, 1.1 * longest, 0.3, 0};
    if (model == GrowthModel::von_bertalanffy) {
        std::vector<int> a;
        std::vector<double> m;
        for (const auto& x : means) {
            a.push_back(x.age);
            m.push_back(x.mean);
        }
        try {
            auto w = ford_walford(a, m);
            if (w.linf > 0.5 * longest && w.linf < 5 * longest) {
                g.linf = w.linf;
                g.k = w.k;
            }
        } catch (const EstimateError&) {
            // Keep the defaults: the fit only needs to start somewhere sensible.
        }
        // Solve for t0 through the mean length of the youngest age.
        double r = means.front().mean / g.linf;
        if (r < 1) {
            g.t0 = means.front().age + std::log(1 - r) / g.k;
        }
    } else {
        g.k = 0.5;
        g.t0 = stats::median(ages);
    }
    return g;
}

}  // namespace

GrowthFit fit_growth(std::span<const double> ages, std::span<const double> lengths,
                     GrowthModel model, std::optional<Growth> start) {
    if (ages.size() != lengths.size()) {
        throw std::invalid_argument("ages and lengths must be equally long");
    }
    if (ages.size() < 4) {
        throw EstimateError("a growth curve needs at least four aged fish");
    }
    if (mean_length_at_age(ages, lengths).size() < 3) {
        throw EstimateError("a growth curve needs fish of at least three ages");
    }
    Growth s = start ? *start : start_values(ages, lengths, model);
    s.model = model;

    auto curve = [&](std::span<const double> p) { return Growth{model, p[0], p[1], p[2]}; };
    auto rss = [&](std::span<const double> p) {
        if (!(p[0] > 0) || !(p[1] > 0)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        Growth g = curve(p);
        double total = 0;
        for (std::size_t i = 0; i < ages.size(); ++i) {
            double e = lengths[i] - g.length(ages[i]);
            total += e * e;
        }
        return total;
    };
    optimize::Options o;
    o.tolerance = 1e-14;
    o.restarts = 4;
    auto best = optimize::nelder_mead(rss, {s.linf, s.k, s.t0}, {0.1 * s.linf, 0.3 * s.k, 0.5}, o);
    if (!best.converged) {
        throw EstimateError("the growth fit did not settle; give start values");
    }

    GrowthFit fit;
    fit.growth = curve(best.x);
    fit.n = ages.size();
    fit.rss = best.value;
    double df = static_cast<double>(fit.n) - 3;
    fit.sigma = std::sqrt(fit.rss / df);

    // Covariance sigma^2 (J'J)^-1 from a central difference Jacobian of the fitted lengths.
    Matrix jtj(3, 3);
    std::vector<double> row(3);
    for (std::size_t i = 0; i < ages.size(); ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            std::vector<double> up = best.x;
            std::vector<double> down = best.x;
            double h = 1e-6 * std::max(std::fabs(best.x[j]), 1e-3);
            up[j] += h;
            down[j] -= h;
            row[j] = (curve(up).length(ages[i]) - curve(down).length(ages[i])) / (2 * h);
        }
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) {
                jtj(a, b) += row[a] * row[b];
            }
        }
    }
    try {
        fit.covariance = inverse_spd(jtj);
    } catch (const EstimateError&) {
        throw EstimateError("the growth parameters cannot be told apart from these fish");
    }
    for (std::size_t j = 0; j < 3; ++j) {
        for (std::size_t k = 0; k < 3; ++k) {
            fit.covariance(j, k) *= fit.sigma * fit.sigma;
        }
        fit.se[j] = std::sqrt(fit.covariance(j, j));
    }
    return fit;
}

GrowthBootstrap bootstrap_growth(std::span<const double> ages, std::span<const double> lengths,
                                 GrowthModel model, int replicates, double level,
                                 std::uint64_t seed) {
    if (replicates < 20) {
        throw InputError("a bootstrap needs at least 20 replicates");
    }
    if (!(level > 0 && level < 1)) {
        throw InputError("a confidence level lies between 0 and 1");
    }
    auto full = fit_growth(ages, lengths, model);
    Random r(seed);
    std::array<std::vector<double>, 3> draws;
    GrowthBootstrap b;
    b.replicates = replicates;
    std::vector<double> a(ages.size());
    std::vector<double> l(ages.size());
    for (int rep = 0; rep < replicates; ++rep) {
        for (std::size_t i = 0; i < ages.size(); ++i) {
            auto k = r.below(ages.size());
            a[i] = ages[k];
            l[i] = lengths[k];
        }
        try {
            auto fit = fit_growth(a, l, model, full.growth);
            draws[0].push_back(fit.growth.linf);
            draws[1].push_back(fit.growth.k);
            draws[2].push_back(fit.growth.t0);
        } catch (const EstimateError&) {
            ++b.failed;
        }
    }
    if (draws[0].size() < 10) {
        throw EstimateError("too few bootstrap fits succeeded to give intervals");
    }
    double tail = (1 - level) / 2;
    for (std::size_t j = 0; j < 3; ++j) {
        b.intervals[j] = {stats::quantile(draws[j], tail), stats::quantile(draws[j], 1 - tail)};
        b.medians[j] = stats::median(draws[j]);
    }
    return b;
}

}  // namespace ow
