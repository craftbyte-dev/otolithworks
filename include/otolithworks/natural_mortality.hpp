#pragma once

#include <optional>
#include <string>
#include <vector>

#include "otolithworks/growth.hpp"

namespace ow {

/// What is known of a stock's life history, which decides the estimators of natural mortality
/// that can be used. Lengths are in centimetres, ages in years and temperature in Celsius.
struct LifeHistory {
    std::optional<double> max_age;
    std::optional<double> linf;
    std::optional<double> k;
    std::optional<double> temperature;
    std::optional<double> age_at_maturity;
};

/// One estimate of M a year, with the method that gave it.
struct MortalityEstimate {
    std::string method;
    double m = 0;
};

/// Hoenig's (1983) regression for fish, M = exp(1.46 - 1.01 ln tmax).
double hoenig(double max_age);
/// Then et al.'s (2015) refit of Hoenig's model, M = 4.899 tmax^-0.916, which they recommend.
double then_max_age(double max_age);
/// Then et al.'s (2015) growth based estimator, M = 4.118 K^0.73 Linf^-0.33.
double then_growth(double linf, double k);
/// Pauly's (1980) regression on Linf, K and mean water temperature.
double pauly(double linf, double k, double temperature);
/// Jensen's (1996) M = 1.5 K from the theory of life history invariants.
double jensen(double k);
/// Alverson and Carney's (1975) M = 3K / (exp(0.38 tmax K) - 1).
double alverson_carney(double max_age, double k);
/// Hewitt and Hoenig's (2005) rule of thumb M = 4.22 / tmax.
double hewitt_hoenig(double max_age);
/// Rikhter and Efanov's (1976) M = 1.521 / tm50^0.72 - 0.155 from the age at 50% maturity.
double rikhter_efanov(double age_at_maturity);

/// Every estimate the life history allows, in a fixed order.
std::vector<MortalityEstimate> estimate_natural_mortality(const LifeHistory& life);

/// The median of a set of estimates, the usual way of combining them when none is preferred.
double median_m(const std::vector<MortalityEstimate>& estimates);

/// Natural mortality at a length rather than for the stock as a whole: Gislason et al.'s
/// (2010) ln M = 0.55 - 1.61 ln L + 1.44 ln Linf + ln K, and Charnov et al.'s (2013)
/// M = K (L / Linf)^-1.5.
double gislason(double length, double linf, double k);
double charnov(double length, double linf, double k);

/// Lorenzen's (1996) M = 3.00 W^-0.288 for a fish of W grams in the wild.
double lorenzen(double weight_g);

/// M at each age from a length-based estimator applied to a growth curve's lengths, scaled so
/// that the mean over the ages from `from` matches `stock_m` when it is given.
std::vector<double> m_at_age(const Growth& growth, int max_age,
                             std::optional<double> stock_m = std::nullopt, int from = 1);

}  // namespace ow
