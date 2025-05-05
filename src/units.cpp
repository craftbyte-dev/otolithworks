#include "otolithworks/units.hpp"

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow::units {

Length parse_length(std::string_view name) {
    auto n = text::lower(text::trim(name));
    if (n == "mm" || n == "millimetres" || n == "millimeters") {
        return Length::mm;
    }
    if (n == "cm" || n == "centimetres" || n == "centimeters") {
        return Length::cm;
    }
    if (n == "in" || n == "inch" || n == "inches") {
        return Length::inch;
    }
    throw InputError("unknown length unit: " + std::string(name) + " (mm, cm or in)");
}

Weight parse_weight(std::string_view name) {
    auto n = text::lower(text::trim(name));
    if (n == "g" || n == "grams") {
        return Weight::g;
    }
    if (n == "kg" || n == "kilograms") {
        return Weight::kg;
    }
    if (n == "t" || n == "tonnes" || n == "tonne") {
        return Weight::tonne;
    }
    if (n == "lb" || n == "lbs" || n == "pounds") {
        return Weight::lb;
    }
    throw InputError("unknown weight unit: " + std::string(name) + " (g, kg, t or lb)");
}

Count parse_count(std::string_view name) {
    auto n = text::lower(text::trim(name));
    if (n == "fish" || n == "1" || n == "units" || n == "individuals") {
        return Count::fish;
    }
    if (n == "thousands" || n == "1000" || n == "000s") {
        return Count::thousands;
    }
    if (n == "millions" || n == "1000000") {
        return Count::millions;
    }
    throw InputError("unknown count unit: " + std::string(name) + " (fish, thousands or millions)");
}

std::string to_string(Length u) {
    switch (u) {
        case Length::mm:
            return "mm";
        case Length::cm:
            return "cm";
        case Length::inch:
            return "in";
    }
    return "";
}

std::string to_string(Weight u) {
    switch (u) {
        case Weight::g:
            return "g";
        case Weight::kg:
            return "kg";
        case Weight::tonne:
            return "t";
        case Weight::lb:
            return "lb";
    }
    return "";
}

std::string to_string(Count u) {
    switch (u) {
        case Count::fish:
            return "fish";
        case Count::thousands:
            return "thousands";
        case Count::millions:
            return "millions";
    }
    return "";
}

double in_cm(Length u) {
    switch (u) {
        case Length::mm:
            return 0.1;
        case Length::cm:
            return 1;
        case Length::inch:
            return 2.54;
    }
    return 1;
}

double in_kg(Weight u) {
    switch (u) {
        case Weight::g:
            return 0.001;
        case Weight::kg:
            return 1;
        case Weight::tonne:
            return 1000;
        case Weight::lb:
            return 0.45359237;
    }
    return 1;
}

double in_fish(Count u) {
    switch (u) {
        case Count::fish:
            return 1;
        case Count::thousands:
            return 1e3;
        case Count::millions:
            return 1e6;
    }
    return 1;
}

double convert(double value, Length from, Length to) {
    return value * in_cm(from) / in_cm(to);
}

double convert(double value, Weight from, Weight to) {
    return value * in_kg(from) / in_kg(to);
}

double tonnes(double numbers_times_weight, Count count, Weight weight) {
    return numbers_times_weight * in_fish(count) * in_kg(weight) / 1000;
}

}  // namespace ow::units
