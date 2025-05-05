#pragma once

#include <string>
#include <string_view>

/// The units a stock's data come in. Laboratories weigh fish in grams and raise catches to
/// thousands of fish; managers want biomass in tonnes. Mixing them silently is the classic
/// way an assessment comes out a thousand times too large.
namespace ow::units {

enum class Length { mm, cm, inch };
enum class Weight { g, kg, tonne, lb };
enum class Count { fish, thousands, millions };

Length parse_length(std::string_view name);
Weight parse_weight(std::string_view name);
Count parse_count(std::string_view name);

std::string to_string(Length u);
std::string to_string(Weight u);
std::string to_string(Count u);

/// Centimetres in one of the unit.
double in_cm(Length u);
/// Kilograms in one of the unit.
double in_kg(Weight u);
/// Fish in one of the unit.
double in_fish(Count u);

/// Converts a length between units.
double convert(double value, Length from, Length to);
double convert(double value, Weight from, Weight to);

/// The tonnes in a sum of numbers (in `count`) times weights (in `weight`).
double tonnes(double numbers_times_weight, Count count, Weight weight);

}  // namespace ow::units
