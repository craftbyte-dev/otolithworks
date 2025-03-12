#pragma once

#include <string>
#include <string_view>

namespace ow {

/// The growth curves fitted to length at age.
enum class GrowthModel {
    /// L(t) = Linf (1 - exp(-K (t - t0))), for fish that grow fastest when young.
    von_bertalanffy,
    /// L(t) = Linf exp(-exp(-g (t - ti))), with an inflection at age ti.
    gompertz,
    /// L(t) = Linf / (1 + exp(-g (t - ti))), symmetric about its inflection.
    logistic,
};

/// "von bertalanffy" (or "vb", "vbgf"), "gompertz" or "logistic". Throws ow::InputError.
GrowthModel parse_growth_model(std::string_view name);
std::string to_string(GrowthModel m);

/// A growth curve with its three parameters. For von Bertalanffy `k` is K and `t0` the
/// theoretical age at zero length; for the sigmoid curves `k` is the rate g and `t0` the age
/// of the inflection.
struct Growth {
    GrowthModel model = GrowthModel::von_bertalanffy;
    double linf = 0;
    double k = 0;
    double t0 = 0;

    /// The mean length at an age.
    double length(double age) const;

    /// The age at which the curve reaches a length, which must lie below Linf (and above the
    /// curve's length at minus infinity, which is zero for the sigmoid curves). Throws
    /// ow::EstimateError otherwise.
    double age(double length) const;

    /// The rate of growth dL/dt at an age, in length units a year.
    double rate(double age) const;

    /// The growth increment expected over `years` for a fish now `length` long: what a tagged
    /// fish should add between release and recapture.
    double increment(double length, double years) const;
};

/// Pauly and Munro's growth performance index phi' = log10 K + 2 log10 Linf, which stays
/// nearly constant within a family and so flags a fit that strays from its relatives. Linf in
/// centimetres, K a year.
double growth_performance(double linf_cm, double k);

/// The longevity 3 / K + t0 that von Bertalanffy growth implies: the age at 95% of Linf.
double longevity(const Growth& g);

}  // namespace ow
