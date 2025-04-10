#include "otolithworks/equilibrium.hpp"

#include <algorithm>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"

namespace ow {

Equilibrium equilibrium(const AgeSchedule& s, const StockRecruit& sr, double f) {
    auto pr = per_recruit(s, f);
    Equilibrium e;
    e.f = f;
    e.recruits = sr.equilibrium_recruits(pr.ssb);
    e.ssb = e.recruits * pr.ssb;
    e.biomass = e.recruits * pr.biomass;
    e.yield = e.recruits * pr.yield;
    return e;
}

std::vector<Equilibrium> equilibrium_curve(const AgeSchedule& s, const StockRecruit& sr,
                                           std::span<const double> fs) {
    std::vector<Equilibrium> out;
    for (double f : fs) {
        out.push_back(equilibrium(s, sr, f));
    }
    return out;
}

Msy msy(const AgeSchedule& s, const StockRecruit& sr, double f_cap) {
    auto unfished = equilibrium(s, sr, 0);
    if (unfished.recruits <= 0) {
        throw EstimateError("the stock cannot replace itself even without fishing");
    }
    Msy out;
    out.b0 = unfished.ssb;
    // The yield curve can have a long flat top; search a grid first so Brent starts on the
    // right hump, then refine around the best grid point.
    double step = f_cap / 300;
    double best_f = 0;
    double best_y = 0;
    for (int i = 1; i <= 300; ++i) {
        double y = equilibrium(s, sr, step * i).yield;
        if (y > best_y) {
            best_y = y;
            best_f = step * i;
        }
    }
    double lo = std::max(0.0, best_f - step);
    double hi = std::min(f_cap, best_f + step);
    auto [f, value] =
        optimize::brent_min([&](double x) { return -equilibrium(s, sr, x).yield; }, lo, hi, 1e-10);
    if (-value < best_y) {
        f = best_f;
    }
    auto at = equilibrium(s, sr, f);
    out.f_msy = f;
    out.msy = at.yield;
    out.b_msy = at.ssb;
    auto alive = [&](double x) { return sr.a * per_recruit(s, x).ssb - 1; };
    if (alive(f_cap) < 0) {
        out.f_crash = optimize::brent_root(alive, f, f_cap, 1e-10);
    }
    return out;
}

}  // namespace ow
