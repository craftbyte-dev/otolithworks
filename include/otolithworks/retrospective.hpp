#pragma once

#include <vector>

#include "otolithworks/tuning.hpp"

namespace ow {

/// What a retrospective run keeps of each peel: the series it estimated, by year from the
/// first year of the catch to the peel's own final year.
struct Peel {
    int last_year = 0;
    std::vector<double> ssb;
    std::vector<double> fbar;
    std::vector<double> recruits;
};

/// The tuned analysis run again with its last years removed one at a time. A pattern of
/// estimates that drift the same way as years are added is a retrospective bias, measured by
/// Mohn's rho: the mean relative difference between each peel's final estimate and the full
/// run's estimate of the same year.
struct Retrospective {
    std::vector<Peel> peels;
    double rho_ssb = 0;
    double rho_fbar = 0;
    double rho_recruits = 0;
};

/// What the series need beyond the analysis.
struct Biomass {
    AgeMatrix stock_weights;
    AgeMatrix maturity;
    double f_before_spawning = 0;
    double m_before_spawning = 0;
    int fbar_from = 0;
    int fbar_to = 0;
};

/// Runs `peels` peels after the full run (which is peel zero). Throws ow::InputError when
/// fewer years would be left than the analysis needs.
Retrospective retrospective(const AgeMatrix& catches, const AgeMatrix& m,
                            const std::vector<AbundanceIndex>& indices,
                            const TuningOptions& options, const Biomass& biomass, int peels = 5);

/// Mohn's rho of one series across peels, the full run first.
double mohns_rho(const std::vector<std::vector<double>>& series);

/// The matrix cut back to end in `last_year`, or unchanged when it already ends by then.
AgeMatrix through(const AgeMatrix& m, int last_year);

}  // namespace ow
