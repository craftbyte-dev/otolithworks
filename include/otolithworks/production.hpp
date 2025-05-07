#pragma once

#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace ow {

/// Biomass dynamic models, which treat the stock as one pool of biomass and need nothing but a
/// catch series and an index of abundance.
enum class Production {
    /// Surplus production r B (1 - B / K), largest at half the carrying capacity.
    schaefer,
    /// r B ln(K / B), largest at K / e: a stock that recovers fast when heavily fished down.
    fox,
    /// (r / p) B (1 - (B / K)^p), with the shape p placing the peak anywhere.
    pella_tomlinson,
};

Production parse_production(std::string_view name);
std::string to_string(Production p);

struct ProductionModel {
    Production model = Production::schaefer;
    double r = 0;
    double k = 0;
    /// The Pella-Tomlinson shape; ignored by the other two.
    double p = 1;

    /// The surplus production of a stock of biomass b in a year.
    double surplus(double b) const;

    double b_msy() const;
    double f_msy() const;
    double msy() const;

    /// The biomass at the start of each year from `b1` in the first, taking each year's catch.
    /// The series has one more year than the catches. Biomass is held at a small floor rather
    /// than driven below zero by a catch the stock could not have yielded; `crashed` counts
    /// the years that happened.
    std::vector<double> project(double b1, std::span<const double> catches,
                                int* crashed = nullptr) const;

    /// The constant catch that keeps biomass `b` where it is.
    double replacement_yield(double b) const { return surplus(b); }
};

}  // namespace ow
