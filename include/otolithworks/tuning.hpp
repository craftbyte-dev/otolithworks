#pragma once

#include <string>
#include <vector>

#include "otolithworks/age_matrix.hpp"
#include "otolithworks/vpa.hpp"

namespace ow {

/// A survey's or a fleet's index of abundance at age, taken `timing` of the way through the
/// year (0.5 for a survey in midsummer of a calendar year).
struct AbundanceIndex {
    std::string name;
    AgeMatrix values;
    double timing = 0.5;
};

/// A VPA whose terminal F is chosen so the analysis agrees with the indices: each index's
/// catchability at age is the geometric mean of index over numbers, and the final year's
/// numbers are what the indices then imply, weighted by how well each index has tracked
/// each age.
struct TunedVpa {
    Vpa vpa;
    std::vector<double> terminal_f;
    /// log catchability by index and age, NaN where an index has no value at that age.
    std::vector<std::vector<double>> log_q;
    /// log index less log fitted index, by index, as matrices shaped like each index.
    std::vector<AgeMatrix> residuals;
    int iterations = 0;
    bool converged = false;
};

struct TuningOptions {
    /// The rules for the oldest ages and the F the iteration starts from.
    VpaOptions vpa;
    int max_iterations = 200;
    /// Stop when no terminal F changes by more than this share.
    double tolerance = 1e-7;
    /// Leave out index values of zero, whose logarithm does not exist, rather than refusing.
    bool skip_zeros = true;
    /// Shrinkage of the final year's F toward the mean F of the same age over the
    /// `shrink_years` before it, as XSA does: the mean counts as one more estimate with this
    /// standard error on the log scale. Zero leaves the indices alone.
    double shrink_se = 0;
    int shrink_years = 5;
};

/// Tunes the analysis. Ages the indices do not cover take their terminal F from the mean of
/// the ages below by the oldest age rule. Throws ow::InputError for an index whose years or
/// ages lie outside the catch, and ow::EstimateError when no index covers any age.
TunedVpa tune(const AgeMatrix& catches, const AgeMatrix& m,
              const std::vector<AbundanceIndex>& indices, const TuningOptions& options);

}  // namespace ow
