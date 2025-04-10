#pragma once

#include <optional>
#include <span>
#include <vector>

#include "otolithworks/per_recruit.hpp"
#include "otolithworks/recruitment.hpp"

namespace ow {

/// The stock a constant F settles to once recruitment answers to the spawning stock.
struct Equilibrium {
    double f = 0;
    double recruits = 0;
    double ssb = 0;
    double biomass = 0;
    double yield = 0;
};

Equilibrium equilibrium(const AgeSchedule& s, const StockRecruit& sr, double f);

std::vector<Equilibrium> equilibrium_curve(const AgeSchedule& s, const StockRecruit& sr,
                                           std::span<const double> fs);

/// Maximum sustainable yield and the reference points around it.
struct Msy {
    double f_msy = 0;
    double msy = 0;
    double b_msy = 0;
    /// The unfished spawning stock.
    double b0 = 0;
    /// The F at which the stock can no longer replace itself; none for a relation that
    /// recruits at any stock size (a ceiling that no F reaches up to the search cap).
    std::optional<double> f_crash;

    double b_msy_over_b0() const { return b0 > 0 ? b_msy / b0 : 0; }
};

/// Finds Fmsy by searching equilibrium yield up to `f_cap`. Throws ow::EstimateError when the
/// stock cannot replace itself even unfished.
Msy msy(const AgeSchedule& s, const StockRecruit& sr, double f_cap = 3);

}  // namespace ow
