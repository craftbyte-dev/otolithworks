#pragma once

#include <span>
#include <string>
#include <vector>

#include "otolithworks/growth_fit.hpp"

namespace ow {

/// Fish of one group, such as one sex or one area.
struct GrowthGroup {
    std::string name;
    std::vector<double> ages;
    std::vector<double> lengths;
};

/// One of Kimura's (1980) likelihood ratio tests: the curves fitted with some parameters shared
/// between the groups, against the curves fitted to each group alone.
struct GrowthHypothesis {
    /// "all parameters equal", "Linf equal", "k equal" or "t0 equal".
    std::string name;
    double rss = 0;
    double chi_square = 0;
    int df = 0;
    double p = 1;
};

struct GrowthComparison {
    std::vector<GrowthFit> fits;
    /// The residual sum of squares with every parameter free.
    double rss = 0;
    std::vector<GrowthHypothesis> hypotheses;
};

/// Compares the von Bertalanffy curves of two groups. Throws ow::EstimateError unless there are
/// exactly two groups and each can carry a curve of its own.
GrowthComparison compare_growth(std::span<const GrowthGroup> groups);

}  // namespace ow
