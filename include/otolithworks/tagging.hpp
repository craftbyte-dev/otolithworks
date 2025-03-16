#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "otolithworks/growth.hpp"
#include "otolithworks/regression.hpp"

namespace ow {

/// A tagged fish measured when it was released and again when it was caught.
struct Recapture {
    double released = 0;
    double recaptured = 0;
    /// Time at liberty in years.
    double years = 0;

    double increment() const { return recaptured - released; }
};

/// Gulland and Holt's plot of growth rate against mean length, which falls on a line of slope
/// -K reaching zero at Linf when growth follows von Bertalanffy.
struct GullandHolt {
    double linf = 0;
    double k = 0;
    Line line;
};

/// Gulland and Holt's estimates. Throws ow::EstimateError with fewer than three fish or a
/// slope that does not fall.
GullandHolt gulland_holt(std::span<const Recapture> fish);

/// Fabens's fit of Linf and K to growth increments, which needs no ages at all. t0 cannot be
/// estimated from increments and is left at zero.
struct FabensFit {
    Growth growth;
    double se_linf = 0;
    double se_k = 0;
    double sigma = 0;
    std::size_t n = 0;
};

/// Fits Fabens's model by least squares from a Gulland and Holt start. Throws
/// ow::EstimateError with fewer than three fish.
FabensFit fit_fabens(std::span<const Recapture> fish);

/// Recaptures a growth analysis should look at before using: a fish that shrank by more than
/// the measurement error, or one caught again too soon for its growth to show.
struct TagScreen {
    std::vector<std::size_t> shrank;
    std::vector<std::size_t> too_soon;
};
TagScreen screen(std::span<const Recapture> fish, double measurement_error, double min_years);

}  // namespace ow
