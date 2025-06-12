#pragma once

#include <span>
#include <string>

#include "otolithworks/per_recruit.hpp"
#include "otolithworks/recruitment.hpp"

namespace ow {

/// The precautionary and MSY reference points by which ICES judges a stock.
struct ReferencePoints {
    /// The spawning stock below which recruitment is impaired, and how it was chosen.
    double blim = 0;
    std::string blim_basis;
    /// Blim raised by the uncertainty of the assessment: Bpa = Blim exp(1.645 sigma).
    double bpa = 0;
    /// The F that in equilibrium drives the stock to Blim, and Fpa below it by the same rule.
    double flim = 0;
    double fpa = 0;
    /// Fmsy, held no higher than Fpa as the advice rule requires.
    double fmsy = 0;
    bool fmsy_capped = false;
    /// The SSB below which the advice rule cuts F, Bpa unless a higher value is chosen.
    double msy_btrigger = 0;
};

/// Where Blim comes from.
enum class BlimBasis {
    /// The break point of a hockey stick fitted to the stock and recruitment pairs.
    hockey_stick,
    /// The lowest spawning stock observed, Bloss, for a stock with no clear break.
    bloss,
};

/// Blim from the pairs of spawning stock and recruitment.
double blim(std::span<const double> ssb, std::span<const double> recruits, BlimBasis basis);

/// Works out the rest from Blim. `sigma_b` and `sigma_f` are the assessment's uncertainty in
/// the final year's SSB and F; ICES uses 0.2 when it has no better figure. Throws
/// ow::EstimateError when even no fishing leaves the stock below Blim.
ReferencePoints reference_points(const AgeSchedule& s, const StockRecruit& sr, double blim,
                                 const std::string& basis, double sigma_b = 0.2,
                                 double sigma_f = 0.2);

/// A stock's state against the reference points, as the advice sheets state it.
struct StockStatus {
    double ssb_over_bpa = 0;
    double f_over_fmsy = 0;
    bool below_blim = false;
    bool below_trigger = false;
    bool above_fpa = false;
    /// "healthy", "overfishing", "overfished" or "overfished and overfishing", from SSB
    /// against MSY Btrigger and F against Fmsy: the quadrants of the Kobe plot.
    std::string kobe;
};

StockStatus status(const ReferencePoints& rp, double ssb, double f);

}  // namespace ow
