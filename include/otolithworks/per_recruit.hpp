#pragma once

#include <cstddef>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "otolithworks/growth.hpp"
#include "otolithworks/length_weight.hpp"
#include "otolithworks/ogive.hpp"

namespace ow {

/// A stock's biology age by age, from `first_age` up, the last age optionally a plus group.
struct AgeSchedule {
    int first_age = 1;
    /// Mean weight in the catch (fish taken through the year) and in the stock at spawning.
    std::vector<double> catch_weight;
    std::vector<double> stock_weight;
    std::vector<double> maturity;
    /// Relative selectivity, scaled so that F at age is F times this.
    std::vector<double> selectivity;
    std::vector<double> m;
    bool plus_group = true;
    /// The shares of the year's F and M taken before spawning.
    double f_before_spawning = 0;
    double m_before_spawning = 0;

    std::size_t size() const { return m.size(); }
    int last_age() const { return first_age + static_cast<int>(size()) - 1; }

    /// Throws ow::InputError naming the first vector of the wrong length, a negative value or
    /// a maturity above one.
    void validate() const;
};

/// What the schedule needs to be built from a growth curve and ogives rather than tables.
struct Biology {
    Growth growth;
    LengthWeight length_weight;
    /// Maturity and selectivity at length; age schedules use the length at each age.
    Ogive maturity;
    Ogive selectivity;
    double m = 0.2;
    int first_age = 1;
    int last_age = 10;
    bool plus_group = true;
    /// When spawning falls in the year, as a share of it. Stock weights are taken then.
    double spawning = 0;
};

/// The schedule of a biology: catch weights at mid-year, stock weights and maturity at
/// spawning, selectivity scaled to peak at one.
AgeSchedule schedule(const Biology& b);

/// Yield, biomass and spawning stock per recruit entering at the first age.
struct PerRecruit {
    double f = 0;
    double yield = 0;
    double catch_numbers = 0;
    double biomass = 0;
    double ssb = 0;
    /// Spawning biomass per recruit as a share of the unfished one.
    double spr = 1;
};

PerRecruit per_recruit(const AgeSchedule& s, double f);

/// Per recruit values over a range of F.
std::vector<PerRecruit> per_recruit_curve(const AgeSchedule& s, std::span<const double> fs);

/// The F with the largest yield per recruit, searched up to `f_cap`. There is none when the
/// yield keeps rising to the cap, as it does for stocks first caught well after maturity.
std::optional<double> f_max(const AgeSchedule& s, double f_cap = 5);

/// F0.1, where the slope of yield per recruit falls to a tenth of its slope at F = 0.
double f_01(const AgeSchedule& s, double f_cap = 5);

/// The F that leaves spawning biomass per recruit at `target` of its unfished level, such as
/// 0.4 for F40%. Throws ow::EstimateError when no F up to `f_cap` brings it that low.
double f_spr(const AgeSchedule& s, double target, double f_cap = 5);

/// Yield per recruit over F and the length at first capture, the classic chart for choosing
/// a mesh: `yields[i][j]` is the yield at `lengths[i]` (the selectivity's 50% length, its
/// spread kept) and `fs[j]`.
struct Isopleth {
    std::vector<double> lengths;
    std::vector<double> fs;
    std::vector<std::vector<double>> yields;

    /// The length and F of the largest yield on the grid.
    std::pair<double, double> best() const;
};

Isopleth isopleth(const Biology& b, std::span<const double> lengths, std::span<const double> fs);

}  // namespace ow
