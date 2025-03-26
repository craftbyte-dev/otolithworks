#include "otolithworks/back_calculation.hpp"

#include <map>

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow {

BackCalculation parse_back_calculation(std::string_view name) {
    auto n = text::lower(text::trim(name));
    for (char& c : n) {
        if (c == ' ' || c == '_') {
            c = '-';
        }
    }
    if (n == "dahl-lea" || n == "direct") {
        return BackCalculation::dahl_lea;
    }
    if (n == "fraser-lee") {
        return BackCalculation::fraser_lee;
    }
    if (n == "sph" || n == "scale-proportional") {
        return BackCalculation::scale_proportional;
    }
    if (n == "bph" || n == "body-proportional") {
        return BackCalculation::body_proportional;
    }
    if (n == "bi" || n == "biological-intercept") {
        return BackCalculation::biological_intercept;
    }
    throw InputError("unknown back-calculation: " + std::string(name) +
                     " (dahl-lea, fraser-lee, sph, bph or bi)");
}

std::string to_string(BackCalculation m) {
    switch (m) {
        case BackCalculation::dahl_lea:
            return "Dahl-Lea";
        case BackCalculation::fraser_lee:
            return "Fraser-Lee";
        case BackCalculation::scale_proportional:
            return "scale proportional";
        case BackCalculation::body_proportional:
            return "body proportional";
        case BackCalculation::biological_intercept:
            return "biological intercept";
    }
    return "";
}

BodyOtolith relate(std::span<const OtolithFish> fish) {
    if (fish.size() < 3) {
        throw EstimateError("a body to otolith relation needs at least three fish");
    }
    std::vector<double> l;
    std::vector<double> r;
    for (const auto& f : fish) {
        l.push_back(f.length);
        r.push_back(f.radius);
    }
    return {fit_line(r, l), fit_line(l, r)};
}

std::vector<double> back_calculate(const OtolithFish& fish, BackCalculation method,
                                   const BodyOtolith& relation, Hatching hatching) {
    if (!(fish.radius > 0) || !(fish.length > 0)) {
        throw InputError("a fish needs a positive length and otolith radius");
    }
    double previous = 0;
    for (double r : fish.annuli) {
        if (!(r > previous) || r > fish.radius) {
            throw InputError("annulus radii must grow outward and lie within the otolith");
        }
        previous = r;
    }
    double lc = fish.length;
    double rc = fish.radius;
    std::vector<double> out;
    for (double ri : fish.annuli) {
        double li = 0;
        switch (method) {
            case BackCalculation::dahl_lea:
                li = lc * ri / rc;
                break;
            case BackCalculation::fraser_lee: {
                double a = relation.length_on_radius.intercept;
                li = a + (lc - a) * ri / rc;
                break;
            }
            case BackCalculation::scale_proportional: {
                double c = relation.radius_on_length.intercept;
                double d = relation.radius_on_length.slope;
                li = -c / d + (lc + c / d) * ri / rc;
                break;
            }
            case BackCalculation::body_proportional: {
                const auto& f = relation.length_on_radius;
                li = lc * f.at(ri) / f.at(rc);
                break;
            }
            case BackCalculation::biological_intercept:
                if (!(rc > hatching.radius)) {
                    throw InputError("the otolith must be larger than it was at hatching");
                }
                li = lc + (ri - rc) * (lc - hatching.length) / (rc - hatching.radius);
                break;
        }
        out.push_back(li);
    }
    return out;
}

std::vector<BackCalculationRow> back_calculation_table(std::span<const OtolithFish> fish,
                                                       BackCalculation method,
                                                       const BodyOtolith& relation,
                                                       Hatching hatching) {
    std::map<int, std::vector<std::vector<double>>> by_age;
    for (const auto& f : fish) {
        by_age[static_cast<int>(f.annuli.size())].push_back(
            back_calculate(f, method, relation, hatching));
    }
    std::vector<BackCalculationRow> out;
    for (const auto& [age, rows] : by_age) {
        BackCalculationRow row;
        row.age = age;
        row.fish = rows.size();
        row.means.assign(static_cast<std::size_t>(age), 0);
        for (const auto& r : rows) {
            for (std::size_t i = 0; i < r.size(); ++i) {
                row.means[i] += r[i] / static_cast<double>(rows.size());
            }
        }
        out.push_back(std::move(row));
    }
    return out;
}

bool shows_lee(std::span<const BackCalculationRow> table, std::size_t min_fish) {
    std::vector<double> first;
    for (const auto& row : table) {
        if (row.fish >= min_fish && !row.means.empty()) {
            first.push_back(row.means.front());
        }
    }
    if (first.size() < 3) {
        return false;
    }
    for (std::size_t i = 1; i < first.size(); ++i) {
        if (!(first[i] < first[i - 1])) {
            return false;
        }
    }
    return true;
}

}  // namespace ow
