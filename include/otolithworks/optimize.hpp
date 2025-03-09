#pragma once

#include <functional>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "otolithworks/matrix.hpp"

namespace ow::optimize {

using Function = std::function<double(std::span<const double>)>;
using Scalar = std::function<double(double)>;

struct Options {
    /// Stop when the spread of the simplex's values falls below this, relative to their size.
    double tolerance = 1e-10;
    int max_evaluations = 20000;
    /// Nelder-Mead stalls on long curved valleys such as the growth curve's Linf and K; starting
    /// again from the best point found clears most of them.
    int restarts = 2;
};

struct Minimum {
    std::vector<double> x;
    double value = 0;
    int evaluations = 0;
    bool converged = false;
};

/// The Nelder-Mead simplex search for a minimum of `f` from `start`, with the first simplex
/// stepping `step` along each axis. A value that is not finite counts as worse than any other,
/// so a model can refuse parameters outside its range by returning infinity or NaN.
Minimum nelder_mead(const Function& f, std::vector<double> start, std::vector<double> step,
                    const Options& options = {});

/// A root of `f` between `lo` and `hi`, by Brent's method. Throws ow::EstimateError when the
/// values at the ends do not differ in sign.
double brent_root(const Scalar& f, double lo, double hi, double tolerance = 1e-12);

/// The first interval of `pieces` equal steps from `lo` to `hi` over which `f` changes sign.
std::optional<std::pair<double, double>> bracket(const Scalar& f, double lo, double hi,
                                                 int pieces = 100);

/// The minimum of `f` on [lo, hi] by Brent's golden section and parabolic search, as the
/// x where it lies and the value there.
std::pair<double, double> brent_min(const Scalar& f, double lo, double hi,
                                    double tolerance = 1e-10);

/// The matrix of second derivatives of `f` at `x` by central differences, with each step a
/// small fraction of the parameter's size.
Matrix hessian(const Function& f, std::span<const double> x);

}  // namespace ow::optimize
