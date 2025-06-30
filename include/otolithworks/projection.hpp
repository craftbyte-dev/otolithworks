#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "otolithworks/per_recruit.hpp"
#include "otolithworks/random.hpp"
#include "otolithworks/recruitment.hpp"

namespace ow {

/// How a management body turns the state of the stock into the fishing it allows.
enum class RuleKind {
    /// The same F every year.
    constant_f,
    /// The same catch every year, whatever F it takes (up to a ceiling).
    constant_catch,
    /// ICES's advice rule: the target F above Btrigger, falling in proportion to SSB below it.
    ices,
    /// The Pacific 40-10 rule: the target F above 40% of B0, none below 10%, a line between.
    forty_ten,
};

RuleKind parse_rule(std::string_view name);
std::string to_string(RuleKind r);

struct HarvestRule {
    RuleKind kind = RuleKind::constant_f;
    double f_target = 0;
    /// The catch of a constant catch rule, in the units yield per recruit times recruits.
    double catch_target = 0;
    double b_trigger = 0;
    double b0 = 0;
    /// The largest change in the catch from one year to the next as a share of last year's
    /// (0.2 for a 20% limit), relaxed when SSB is below Btrigger. Zero means no limit.
    double max_change = 0;
    /// The highest F any rule may ask for.
    double f_cap = 3;

    /// The F the rule asks for at a spawning stock; for constant catch, its target is solved
    /// for by the projection instead.
    double f_for(double ssb) const;
};

/// One year of a projection.
struct ProjectedYear {
    int year = 0;
    double ssb = 0;
    double biomass = 0;
    double recruits = 0;
    double f = 0;
    double catch_numbers = 0;
    double yield = 0;
};

struct ProjectionSetup {
    AgeSchedule schedule;
    StockRecruit recruitment;
    /// Numbers at each age at the start of the first year.
    std::vector<double> start;
    int first_year = 0;
    int years = 10;
    /// The sigma of lognormal recruitment deviations; with zero, recruitment is the median of
    /// the relation, and the generator is not used.
    double recruitment_sigma = 0;
    /// The lag one autocorrelation of the deviations, for stocks whose good and bad years come
    /// in runs. The deviations keep their sigma whatever rho is.
    double recruitment_rho = 0;
    /// The catch of the year before the first, for the TAC change limit.
    std::optional<double> last_catch;
};

/// Projects the stock forward a year at a time: spawning stock at the start of the year, the
/// rule's F, the catch by Baranov, then survivors age into the next year with a plus group,
/// and recruits enter at the first age from the spawning stock of first-age years before.
/// Throws ow::InputError when the start does not match the schedule's ages.
std::vector<ProjectedYear> project(const ProjectionSetup& setup, const HarvestRule& rule,
                                   Random* random = nullptr);

/// Many projections with recruitment drawn afresh in each, summarised year by year.
struct ProjectionSummary {
    std::vector<int> years;
    /// Percentiles 5, 25, 50, 75 and 95 of each quantity, by year.
    std::vector<std::array<double, 5>> ssb;
    std::vector<std::array<double, 5>> yield;
    std::vector<std::array<double, 5>> f;
    /// The share of runs with SSB below Blim in each year, and the largest of those shares,
    /// which is how ICES states the risk of a rule.
    std::vector<double> risk;
    double max_risk = 0;
    int replicates = 0;
};

/// Runs `replicates` projections from one seed. With no recruitment sigma every run is the
/// same, and the percentiles collapse to the deterministic projection.
ProjectionSummary project_many(const ProjectionSetup& setup, const HarvestRule& rule,
                               int replicates, double b_lim, std::uint64_t seed);

}  // namespace ow
