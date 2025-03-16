#include "otolithworks/tagging.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "otolithworks/error.hpp"
#include "otolithworks/matrix.hpp"
#include "otolithworks/optimize.hpp"

namespace ow {

GullandHolt gulland_holt(std::span<const Recapture> fish) {
    if (fish.size() < 3) {
        throw EstimateError("Gulland and Holt's plot needs at least three recaptures");
    }
    std::vector<double> mean;
    std::vector<double> rate;
    for (const auto& f : fish) {
        if (!(f.years > 0)) {
            throw InputError("a recapture needs a positive time at liberty");
        }
        mean.push_back((f.released + f.recaptured) / 2);
        rate.push_back(f.increment() / f.years);
    }
    GullandHolt g;
    g.line = fit_line(mean, rate);
    if (!(g.line.slope < 0)) {
        throw EstimateError("growth rate does not fall with length, so no Linf can be found");
    }
    g.k = -g.line.slope;
    g.linf = g.line.intercept / g.k;
    return g;
}

FabensFit fit_fabens(std::span<const Recapture> fish) {
    if (fish.size() < 3) {
        throw EstimateError("Fabens's method needs at least three recaptures");
    }
    double longest = 0;
    for (const auto& f : fish) {
        if (!(f.years > 0)) {
            throw InputError("a recapture needs a positive time at liberty");
        }
        longest = std::max(longest, std::max(f.released, f.recaptured));
    }
    double linf = 1.2 * longest;
    double k = 0.3;
    try {
        auto g = gulland_holt(fish);
        if (g.linf > longest && g.linf < 5 * longest) {
            linf = g.linf;
            k = g.k;
        }
    } catch (const EstimateError&) {
        // A rough start is enough for the search.
    }
    auto predicted = [](double l, double years, double li, double ki) {
        return (li - l) * (1 - std::exp(-ki * years));
    };
    auto rss = [&](std::span<const double> p) {
        if (!(p[1] > 0) || !(p[0] > 0)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        double total = 0;
        for (const auto& f : fish) {
            double e = f.increment() - predicted(f.released, f.years, p[0], p[1]);
            total += e * e;
        }
        return total;
    };
    optimize::Options o;
    o.tolerance = 1e-14;
    auto best = optimize::nelder_mead(rss, {linf, k}, {0.1 * linf, 0.3 * k}, o);

    FabensFit fit;
    fit.growth = Growth{GrowthModel::von_bertalanffy, best.x[0], best.x[1], 0};
    fit.n = fish.size();
    double df = static_cast<double>(fit.n) - 2;
    fit.sigma = df > 0 ? std::sqrt(best.value / df) : 0;
    Matrix jtj(2, 2);
    for (const auto& f : fish) {
        double e = std::exp(-best.x[1] * f.years);
        double d_linf = 1 - e;
        double d_k = (best.x[0] - f.released) * f.years * e;
        jtj(0, 0) += d_linf * d_linf;
        jtj(0, 1) += d_linf * d_k;
        jtj(1, 0) += d_linf * d_k;
        jtj(1, 1) += d_k * d_k;
    }
    if (df > 0) {
        try {
            auto cov = inverse_spd(jtj);
            fit.se_linf = fit.sigma * std::sqrt(cov(0, 0));
            fit.se_k = fit.sigma * std::sqrt(cov(1, 1));
        } catch (const EstimateError&) {
            // Times at liberty all alike leave Linf and K inseparable; report no errors.
        }
    }
    return fit;
}

TagScreen screen(std::span<const Recapture> fish, double measurement_error, double min_years) {
    TagScreen s;
    for (std::size_t i = 0; i < fish.size(); ++i) {
        if (fish[i].increment() < -measurement_error) {
            s.shrank.push_back(i);
        }
        if (fish[i].years < min_years) {
            s.too_soon.push_back(i);
        }
    }
    return s;
}

}  // namespace ow
