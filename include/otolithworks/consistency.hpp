#pragma once

#include <cstddef>
#include <vector>

#include "otolithworks/age_matrix.hpp"

namespace ow {

/// How well a survey tracks its cohorts from one age to the next: the log index of a cohort at
/// age a against the same cohort at a + 1 a year later. A survey that measures abundance
/// well gives strong positive correlations; one that does not gives scatter, and a tuned
/// assessment should lean on it less.
struct AgePair {
    int age = 0;
    std::size_t cohorts = 0;
    double r = 0;
    /// The slope of log index at a + 1 on log index at a, near exp(-Z) times the ratio of
    /// catchabilities on the raw scale but simply positive when the survey tracks cohorts.
    double slope = 0;
};

/// Throws ow::EstimateError when no pair of ages has three cohorts with positive indices.
std::vector<AgePair> internal_consistency(const AgeMatrix& index);

/// The mean correlation over the pairs with at least `min_cohorts` cohorts.
double mean_consistency(const std::vector<AgePair>& pairs, std::size_t min_cohorts = 5);

}  // namespace ow
