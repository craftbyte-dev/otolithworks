#pragma once

#include "otolithworks/catch_curve.hpp"
#include "otolithworks/growth.hpp"
#include "otolithworks/length_frequency.hpp"
#include "otolithworks/regression.hpp"

/// Assessment from the lengths in the catch alone, for stocks with no ages and no index.
namespace ow {

/// The length at which a cohort's biomass peaks without fishing, by Beverton's
/// Lopt = Linf 3 / (3 + M / K).
double optimum_length(double linf, double m_over_k);

/// Froese's (2004) three indicators of a catch's length composition, with the lengths they
/// rest on. A healthy fishery lands only mature fish (Pmat near 100%), mostly at the optimum
/// length (Popt near 100%), and leaves the large old fish (Pmega under about 30%).
struct FroeseIndicators {
    double lopt = 0;
    double lmat = 0;
    double pmat = 0;
    double popt = 0;
    double pmega = 0;
    double lmean = 0;
    /// The mean of the largest 5% of the catch, against Linf.
    double lmax5 = 0;
    /// The sum of the three, which Cope and Punt use to tell what the catch can show.
    double sum() const { return pmat + popt + pmega; }
};

FroeseIndicators froese(const LengthFrequency& catch_lengths, double linf, double m_over_k,
                        double lmat);

/// Beverton and Holt's estimate of Z from the mean length of fish above the length of full
/// selection Lc: Z = K (Linf - Lmean) / (Lmean - Lc). Throws ow::EstimateError when no fish
/// are above Lc or their mean is not below Linf.
double beverton_holt_z(const LengthFrequency& catch_lengths, const Growth& growth, double lc);

/// Pauly's length-converted catch curve: each class's numbers divided by the time a fish
/// takes to grow through it, against the age at its mid length, give Z from the slope over
/// the classes from `from` up to the last below `to` (a share of Linf, 0.9 by default, past
/// which growth is too slow to age by).
CatchCurve length_converted_catch_curve(const LengthFrequency& catch_lengths, const Growth& growth,
                                        double from, double to_share = 0.9);

/// The Powell-Wetherall plot: for each cut-off length L' above full selection, the mean length
/// of the fish above it, less L', against L'. Under von Bertalanffy growth and constant Z the
/// points fall on a line whose intercept and slope give Linf and Z/K without any ages.
struct PowellWetherall {
    double linf = 0;
    double z_over_k = 0;
    Line line;
};

/// Uses the lower edges of the classes from `from` up to the last that leaves `min_fish` fish
/// above it. Throws ow::EstimateError with fewer than three such cut-offs or a slope that does
/// not fall.
PowellWetherall powell_wetherall(const LengthFrequency& catch_lengths, double from,
                                 double min_fish = 10);

}  // namespace ow
