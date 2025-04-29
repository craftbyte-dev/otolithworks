#pragma once

#include <span>
#include <vector>

#include "otolithworks/age_matrix.hpp"

namespace ow {

/// The choices a virtual population analysis has to be told.
struct VpaOptions {
    /// F at each age in the final year, which the catches alone cannot give.
    std::vector<double> terminal_f;
    /// F on the oldest true age in earlier years, as a multiple of the mean F of the
    /// `oldest_from` ages below it. A plus group then takes the F of the oldest true age.
    double oldest_ratio = 1;
    int oldest_from = 3;
    /// Use Pope's approximation instead of solving the catch equation exactly.
    bool pope = false;
};

/// The numbers and fishing mortality the catches imply.
struct Vpa {
    AgeMatrix n;
    AgeMatrix f;

    /// The mean F over a range of ages in each year.
    std::vector<double> fbar(int from, int to) const;

    /// Recruitment, the numbers at the first age, by year.
    std::vector<double> recruits() const;

    /// Spawning stock biomass by year from weights and maturity at age, with the shares of F
    /// and M before spawning.
    std::vector<double> ssb(const AgeMatrix& weights, const AgeMatrix& maturity, const AgeMatrix& m,
                            double f_before = 0, double m_before = 0) const;

    /// Total biomass at the start of each year.
    std::vector<double> biomass(const AgeMatrix& weights) const;
};

/// Runs the analysis back from the final year. `m` gives natural mortality by year and age
/// and must cover the same years and ages as the catch. Throws ow::InputError for shapes that
/// do not agree or a terminal F of the wrong length, and ow::EstimateError for catches the
/// survivors cannot account for.
Vpa vpa(const AgeMatrix& catches, const AgeMatrix& m, const VpaOptions& options);

/// A matrix of one value everywhere, shaped like another: a constant M.
AgeMatrix constant_like(const AgeMatrix& shape, double value);

}  // namespace ow
