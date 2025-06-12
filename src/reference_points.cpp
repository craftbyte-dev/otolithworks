#include "otolithworks/reference_points.hpp"

#include <algorithm>
#include <cmath>

#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"

namespace ow {

double blim(std::span<const double> ssb, std::span<const double> recruits, BlimBasis basis) {
    if (ssb.empty()) {
        throw EstimateError("Blim needs years of spawning stock");
    }
    if (basis == BlimBasis::bloss) {
        return *std::min_element(ssb.begin(), ssb.end());
    }
    return fit_recruitment(ssb, recruits, Recruitment::hockey_stick).relation.b;
}

ReferencePoints reference_points(const AgeSchedule& s, const StockRecruit& sr, double b_lim,
                                 const std::string& basis, double sigma_b, double sigma_f) {
    if (!(b_lim > 0)) {
        throw InputError("Blim must be positive");
    }
    if (sigma_b < 0 || sigma_f < 0) {
        throw InputError("the assessment's uncertainty cannot be negative");
    }
    double b0 = equilibrium(s, sr, 0).ssb;
    if (b0 <= b_lim) {
        throw EstimateError("even with no fishing the stock settles below Blim");
    }
    ReferencePoints rp;
    rp.blim = b_lim;
    rp.blim_basis = basis;
    rp.bpa = b_lim * std::exp(1.645 * sigma_b);
    rp.msy_btrigger = rp.bpa;
    // Flim: equilibrium SSB falls with F, so the F that reaches Blim lies between none and
    // the F at which the stock collapses.
    auto gap = [&](double f) { return equilibrium(s, sr, f).ssb - b_lim; };
    double hi = 1;
    while (gap(hi) > 0) {
        hi *= 2;
        if (hi > 50) {
            throw EstimateError("no F drives the stock down to Blim");
        }
    }
    rp.flim = optimize::brent_root(gap, 0, hi, 1e-12);
    rp.fpa = rp.flim / std::exp(1.645 * sigma_f);
    double f_msy = msy(s, sr).f_msy;
    rp.fmsy_capped = f_msy > rp.fpa;
    rp.fmsy = std::min(f_msy, rp.fpa);
    return rp;
}

StockStatus status(const ReferencePoints& rp, double ssb, double f) {
    StockStatus st;
    st.ssb_over_bpa = rp.bpa > 0 ? ssb / rp.bpa : 0;
    st.f_over_fmsy = rp.fmsy > 0 ? f / rp.fmsy : 0;
    st.below_blim = ssb < rp.blim;
    st.below_trigger = ssb < rp.msy_btrigger;
    st.above_fpa = f > rp.fpa;
    bool overfishing = f > rp.fmsy;
    if (st.below_trigger) {
        st.kobe = overfishing ? "overfished and overfishing" : "overfished";
    } else {
        st.kobe = overfishing ? "overfishing" : "healthy";
    }
    return st;
}

}  // namespace ow
