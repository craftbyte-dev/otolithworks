#pragma once

#include <cstddef>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace ow {

enum class Recruitment {
    /// R = a S / (1 + b S), rising to a ceiling of a / b.
    beverton_holt,
    /// R = a S exp(-b S), falling again at high spawning stock.
    ricker,
    /// R = a min(S, b): recruitment in proportion to the stock below a break point b and
    /// constant above it, as ICES uses to set Blim.
    hockey_stick,
};

Recruitment parse_recruitment(std::string_view name);
std::string to_string(Recruitment r);

/// A stock-recruitment relation with its two parameters, in the units of the data it came
/// from (recruits in thousands and spawning stock in tonnes, say).
struct StockRecruit {
    Recruitment model = Recruitment::beverton_holt;
    double a = 0;
    double b = 0;

    double recruits(double ssb) const;

    /// The equilibrium recruitment and spawning stock for a spawning stock per recruit `spr`
    /// (as per_recruit's ssb gives it): the point where the line S = spr R meets the curve.
    /// Zero when the stock cannot replace itself at that SPR.
    double equilibrium_recruits(double ssb_per_recruit) const;
    double equilibrium_ssb(double ssb_per_recruit) const;

    /// The steepness h: the share of unfished recruitment produced at a fifth of the unfished
    /// spawning stock. For Beverton-Holt it runs from 0.2 (recruits in proportion to spawners)
    /// to 1 (recruitment independent of them).
    double steepness(double unfished_ssb_per_recruit) const;

    /// The Beverton-Holt relation with steepness `h` and unfished recruitment `r0`.
    static StockRecruit beverton_holt_from(double h, double r0, double unfished_ssb_per_recruit);
};

/// A relation fitted to pairs of spawning stock and the recruitment it produced, with
/// lognormal errors.
struct RecruitmentFit {
    StockRecruit relation;
    /// The standard deviation of the log residuals.
    double sigma = 0;
    /// The lag one autocorrelation of the log residuals: runs of good and bad years.
    double rho = 0;
    std::vector<double> residuals;
    std::size_t n = 0;
    /// A Beverton-Holt fit whose curve has flattened to its ceiling a / b before the smallest
    /// spawning stock: the data show recruitment without any relation to the stock.
    bool flat = false;
    double aic() const;
};

/// Throws ow::EstimateError with fewer than three pairs and ow::InputError for a spawning
/// stock or recruitment that is not positive.
RecruitmentFit fit_recruitment(std::span<const double> ssb, std::span<const double> recruits,
                               Recruitment model);

/// The mean of the log residuals' bias correction, exp(sigma^2 / 2), that turns the median
/// recruitment of a lognormal fit into its mean.
double lognormal_mean_factor(double sigma);

}  // namespace ow
