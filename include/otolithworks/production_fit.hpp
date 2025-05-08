#pragma once

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "otolithworks/production.hpp"

namespace ow {

/// A production model fitted to an index of abundance by observation error: the biomass
/// follows the model exactly from its first year, and the index is that biomass times a
/// catchability, seen through lognormal error.
struct ProductionFit {
    ProductionModel model;
    /// The biomass in the first year as a share of K.
    double depletion = 1;
    double q = 0;
    double sigma = 0;
    /// Biomass at the start of each year, one more than the catches.
    std::vector<double> biomass;
    /// log index less log q B, NaN in years without an index.
    std::vector<double> residuals;
    std::size_t n = 0;
    /// Years in which the catch was more than the fitted stock could give.
    int crashed = 0;

    /// AIC with the variance counted among the parameters.
    double aic(int parameters) const;

    /// Biomass over Bmsy and exploitation over Fmsy (catch over biomass) for each year with a
    /// catch.
    std::vector<double> b_ratio() const;
    std::vector<double> f_ratio(std::span<const double> catches) const;
};

struct ProductionOptions {
    Production model = Production::schaefer;
    /// The Pella-Tomlinson shape.
    double shape = 1;
    /// The first year's biomass as a share of K, or free to be estimated when not given.
    std::optional<double> depletion = 1.0;
};

/// Fits r and K (and the starting depletion when it is free) by least squares on the log
/// index, from several starts. `index` holds NaN for years without one. Throws
/// ow::EstimateError with fewer than four index years, and ow::InputError for an index that
/// is not positive or series of different lengths.
ProductionFit fit_production(std::span<const double> catches, std::span<const double> index,
                             const ProductionOptions& options);

}  // namespace ow
