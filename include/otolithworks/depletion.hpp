#pragma once

#include <span>

#include "otolithworks/mark_recapture.hpp"
#include "otolithworks/regression.hpp"

namespace ow {

/// A closed population fished down: its starting size and the gear's catchability.
struct Depletion {
    PopulationEstimate n0;
    double q = 0;
    Line line;
};

/// Leslie's method: catch per unit effort falls in a line against the catch already taken,
/// reaching zero at the starting population. Throws ow::EstimateError when catch rates do
/// not fall, and ow::InputError for an effort that is not positive.
Depletion leslie(std::span<const double> catches, std::span<const double> effort,
                 double level = 0.95);

/// DeLury's method: log catch per unit effort falls in a line against the effort already
/// spent. Every catch must be positive.
Depletion delury(std::span<const double> catches, std::span<const double> effort,
                 double level = 0.95);

/// Zippin's maximum likelihood removal estimate from passes of equal effort, such as an
/// electrofishing survey of a stream reach: the population and the chance a fish is caught
/// on a pass.
struct Removal {
    PopulationEstimate n;
    double p = 0;
    double total = 0;
};

/// Throws ow::EstimateError when the catches do not fall from pass to pass enough to bound
/// the population.
Removal removal(std::span<const double> catches, double level = 0.95);

}  // namespace ow
