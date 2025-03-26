#pragma once

#include <cstddef>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "otolithworks/regression.hpp"

namespace ow {

/// A fish measured at capture with its otolith read along one axis: the radius at its edge and
/// the radius to each annulus, from the core outwards.
struct OtolithFish {
    double length = 0;
    double radius = 0;
    std::vector<double> annuli;
};

/// The ways of turning an annulus radius into the length the fish had when it was laid down.
enum class BackCalculation {
    /// Direct proportion: L_i = Lc R_i / Rc.
    dahl_lea,
    /// Fraser-Lee: L_i = a + (Lc - a) R_i / Rc, with a the intercept of length on radius.
    fraser_lee,
    /// Whitney and Carlander's scale proportional hypothesis, from radius regressed on length.
    scale_proportional,
    /// Francis's body proportional hypothesis, from length regressed on radius.
    body_proportional,
    /// Campana's biological intercept: the line through the fish at capture and at hatching.
    biological_intercept,
};

BackCalculation parse_back_calculation(std::string_view name);
std::string to_string(BackCalculation m);

/// The body to otolith relation of a sample, both ways round.
struct BodyOtolith {
    Line length_on_radius;
    Line radius_on_length;
};

/// Fits the relation from the sample's lengths and radii at capture. Throws
/// ow::EstimateError with fewer than three fish.
BodyOtolith relate(std::span<const OtolithFish> fish);

/// A fish's length and otolith radius at hatching, for the biological intercept.
struct Hatching {
    double length = 0;
    double radius = 0;
};

/// The back-calculated length at each of a fish's annuli. Throws ow::InputError for an
/// annulus outside the otolith or radii that do not grow outward.
std::vector<double> back_calculate(const OtolithFish& fish, BackCalculation method,
                                   const BodyOtolith& relation, Hatching hatching = {});

/// Mean back-calculated length at each annulus, for the fish of each age at capture. When the
/// means at an annulus fall with age at capture, the faster growers have been fished out or
/// the method is biased: Lee's phenomenon.
struct BackCalculationRow {
    int age = 0;
    std::size_t fish = 0;
    /// The mean length at annulus 1, 2 ... age.
    std::vector<double> means;
};
std::vector<BackCalculationRow> back_calculation_table(std::span<const OtolithFish> fish,
                                                       BackCalculation method,
                                                       const BodyOtolith& relation,
                                                       Hatching hatching = {});

/// Whether the means at annulus 1 fall steadily with age at capture across the ages with
/// at least `min_fish` fish.
bool shows_lee(std::span<const BackCalculationRow> table, std::size_t min_fish = 3);

}  // namespace ow
