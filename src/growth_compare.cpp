#include "otolithworks/growth_compare.hpp"

#include <array>
#include <cmath>
#include <limits>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

namespace {

double rss_of(const GrowthGroup& g, double linf, double k, double t0) {
    Growth curve{GrowthModel::von_bertalanffy, linf, k, t0};
    double total = 0;
    for (std::size_t i = 0; i < g.ages.size(); ++i) {
        double e = g.lengths[i] - curve.length(g.ages[i]);
        total += e * e;
    }
    return total;
}

/// The least residual sum of squares over both groups with the parameters in `shared` (0 Linf,
/// 1 k, 2 t0) held common, starting from the separate fits.
double constrained_rss(std::span<const GrowthGroup> groups, const std::vector<GrowthFit>& fits,
                       const std::array<bool, 3>& shared) {
    // The free parameters: one of each shared, two of each that is not.
    std::vector<double> start;
    std::vector<double> step;
    for (std::size_t j = 0; j < 3; ++j) {
        std::array<double, 2> v{};
        for (std::size_t g = 0; g < 2; ++g) {
            const auto& c = fits[g].growth;
            v[g] = j == 0 ? c.linf : (j == 1 ? c.k : c.t0);
        }
        if (shared[j]) {
            start.push_back((v[0] + v[1]) / 2);
            step.push_back(j == 2 ? 0.3 : 0.1 * start.back());
        } else {
            for (double x : v) {
                start.push_back(x);
                step.push_back(j == 2 ? 0.3 : 0.1 * x);
            }
        }
    }
    auto unpack = [&](std::span<const double> p, std::size_t g) {
        std::array<double, 3> out{};
        std::size_t at = 0;
        for (std::size_t j = 0; j < 3; ++j) {
            if (shared[j]) {
                out[j] = p[at++];
            } else {
                out[j] = p[at + g];
                at += 2;
            }
        }
        return out;
    };
    auto objective = [&](std::span<const double> p) {
        double total = 0;
        for (std::size_t g = 0; g < 2; ++g) {
            auto q = unpack(p, g);
            if (!(q[0] > 0) || !(q[1] > 0)) {
                return std::numeric_limits<double>::quiet_NaN();
            }
            total += rss_of(groups[g], q[0], q[1], q[2]);
        }
        return total;
    };
    optimize::Options o;
    o.tolerance = 1e-14;
    o.restarts = 4;
    return optimize::nelder_mead(objective, start, step, o).value;
}

}  // namespace

GrowthComparison compare_growth(std::span<const GrowthGroup> groups) {
    if (groups.size() != 2) {
        throw EstimateError("a comparison of growth needs exactly two groups, not " +
                            std::to_string(groups.size()));
    }
    GrowthComparison c;
    std::size_t n = 0;
    for (const auto& g : groups) {
        try {
            c.fits.push_back(fit_growth(g.ages, g.lengths));
        } catch (const EstimateError& e) {
            throw EstimateError("group " + g.name + ": " + e.what());
        }
        c.rss += c.fits.back().rss;
        n += g.ages.size();
    }
    struct Test {
        const char* name;
        std::array<bool, 3> shared;
    };
    const Test tests[] = {{"all parameters equal", {true, true, true}},
                          {"Linf equal", {true, false, false}},
                          {"k equal", {false, true, false}},
                          {"t0 equal", {false, false, true}}};
    double nn = static_cast<double>(n);
    for (const auto& t : tests) {
        GrowthHypothesis h;
        h.name = t.name;
        h.rss = std::max(constrained_rss(groups, c.fits, t.shared), c.rss);
        h.df = 0;
        for (bool s : t.shared) {
            h.df += s ? 1 : 0;
        }
        h.chi_square = nn * std::log(h.rss / c.rss);
        h.p = stats::chi_square_sf(h.chi_square, h.df);
        c.hypotheses.push_back(h);
    }
    return c;
}

}  // namespace ow
