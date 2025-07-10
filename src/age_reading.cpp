#include "otolithworks/age_reading.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

#include "otolithworks/error.hpp"
#include "otolithworks/matrix.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

Precision precision(const Readings& ages) {
    if (ages.empty()) {
        throw EstimateError("precision needs fish read by more than one reader");
    }
    std::size_t readers = ages.front().size();
    if (readers < 2) {
        throw EstimateError("precision needs at least two readings of each fish");
    }
    Precision p;
    p.fish = ages.size();
    double ape = 0;
    double cv = 0;
    std::size_t scored = 0;
    double exact = 0;
    double one = 0;
    for (std::size_t f = 0; f < ages.size(); ++f) {
        const auto& a = ages[f];
        if (a.size() != readers) {
            throw InputError("fish " + std::to_string(f + 1) + " has " + std::to_string(a.size()) +
                             " readings, not " + std::to_string(readers));
        }
        auto [lo, hi] = std::minmax_element(a.begin(), a.end());
        if (*lo < 0) {
            throw InputError("fish " + std::to_string(f + 1) + " has a negative age");
        }
        exact += *lo == *hi ? 1 : 0;
        one += *hi - *lo <= 1 ? 1 : 0;
        double mean = 0;
        for (int x : a) {
            mean += x;
        }
        mean /= static_cast<double>(readers);
        if (mean <= 0) {
            continue;
        }
        double abs_dev = 0;
        double sq_dev = 0;
        for (int x : a) {
            abs_dev += std::fabs(x - mean);
            sq_dev += (x - mean) * (x - mean);
        }
        ape += 100 * abs_dev / static_cast<double>(readers) / mean;
        cv += 100 * std::sqrt(sq_dev / static_cast<double>(readers - 1)) / mean;
        ++scored;
    }
    double n = static_cast<double>(ages.size());
    p.exact = exact / n;
    p.within_one = one / n;
    if (scored > 0) {
        p.ape = ape / static_cast<double>(scored);
        p.cv = cv / static_cast<double>(scored);
    }
    return p;
}

std::vector<AgePrecision> precision_by_age(const Readings& ages) {
    // Check the readings once, as precision() does, before grouping them.
    (void)precision(ages);
    std::map<int, Readings> by;
    for (const auto& fish : ages) {
        double mean = 0;
        for (int a : fish) {
            mean += a;
        }
        mean /= static_cast<double>(fish.size());
        by[static_cast<int>(std::lround(mean))].push_back(fish);
    }
    std::vector<AgePrecision> out;
    for (const auto& [age, fish] : by) {
        auto p = precision(fish);
        out.push_back({age, fish.size(), p.exact, p.cv});
    }
    return out;
}

double chang_d(const Precision& p, std::size_t readers) {
    if (readers < 2) {
        throw EstimateError("Chang's D needs two or more readers");
    }
    return p.cv / std::sqrt(static_cast<double>(readers));
}

namespace {

void check_pairs(std::span<const int> one, std::span<const int> two) {
    if (one.size() != two.size()) {
        throw std::invalid_argument("the two readers must have read the same fish");
    }
    if (one.empty()) {
        throw EstimateError("a comparison of readers needs fish read by both");
    }
}

}  // namespace

std::vector<BiasRow> bias_table(std::span<const int> one, std::span<const int> two) {
    check_pairs(one, two);
    std::map<int, std::vector<double>> by;
    for (std::size_t i = 0; i < one.size(); ++i) {
        by[one[i]].push_back(two[i]);
    }
    std::vector<BiasRow> out;
    for (const auto& [age, reads] : by) {
        BiasRow r;
        r.age = age;
        r.n = reads.size();
        r.mean = stats::mean(reads);
        if (reads.size() > 1) {
            r.se = stats::sd(reads) / std::sqrt(static_cast<double>(reads.size()));
            if (r.se > 0) {
                double t = (r.mean - age) / r.se;
                r.p = 2 * (1 - stats::t_cdf(std::fabs(t), static_cast<double>(r.n) - 1));
            } else if (r.mean != age) {
                r.p = 0;
            }
        }
        out.push_back(r);
    }
    return out;
}

Symmetry bowker(std::span<const int> one, std::span<const int> two) {
    check_pairs(one, two);
    std::map<std::pair<int, int>, double> cells;
    for (std::size_t i = 0; i < one.size(); ++i) {
        cells[{one[i], two[i]}] += 1;
    }
    Symmetry s;
    std::map<std::pair<int, int>, bool> seen;
    for (const auto& [ij, n] : cells) {
        auto [i, j] = ij;
        if (i == j) {
            continue;
        }
        std::pair<int, int> key{std::min(i, j), std::max(i, j)};
        if (seen[key]) {
            continue;
        }
        seen[key] = true;
        double a = cells.count({i, j}) ? cells.at({i, j}) : 0;
        double b = cells.count({j, i}) ? cells.at({j, i}) : 0;
        s.chi_square += (a - b) * (a - b) / (a + b);
        ++s.df;
    }
    s.p = s.df > 0 ? stats::chi_square_sf(s.chi_square, s.df) : 1;
    return s;
}

Symmetry evans_hoenig(std::span<const int> one, std::span<const int> two) {
    check_pairs(one, two);
    // Fish put older by reader one, and by reader two, at each distance from the diagonal.
    std::map<int, std::pair<double, double>> by_distance;
    for (std::size_t i = 0; i < one.size(); ++i) {
        int d = one[i] - two[i];
        if (d > 0) {
            by_distance[d].first += 1;
        } else if (d < 0) {
            by_distance[-d].second += 1;
        }
    }
    Symmetry s;
    for (const auto& [d, counts] : by_distance) {
        auto [a, b] = counts;
        s.chi_square += (a - b) * (a - b) / (a + b);
        ++s.df;
    }
    s.p = s.df > 0 ? stats::chi_square_sf(s.chi_square, s.df) : 1;
    return s;
}

double AgeingError::accuracy(int age) const {
    if (age < first || age > last()) {
        return 1;
    }
    auto i = static_cast<std::size_t>(age - first);
    return p[i][i];
}

AgeingError ageing_error(std::span<const int> reference, std::span<const int> reader) {
    check_pairs(reference, reader);
    auto [lo, hi] = std::minmax_element(reference.begin(), reference.end());
    AgeingError e;
    e.first = *lo;
    auto size = static_cast<std::size_t>(*hi - *lo + 1);
    std::vector<std::vector<double>> counts(size, std::vector<double>(size, 0));
    for (std::size_t k = 0; k < reference.size(); ++k) {
        auto i = static_cast<std::size_t>(reference[k] - e.first);
        int read = std::clamp(reader[k], *lo, *hi);
        auto j = static_cast<std::size_t>(read - e.first);
        counts[i][j] += 1;
    }
    e.p.assign(size, std::vector<double>(size, 0));
    for (std::size_t i = 0; i < size; ++i) {
        double total = 0;
        for (double c : counts[i]) {
            total += c;
        }
        for (std::size_t j = 0; j < size; ++j) {
            e.p[i][j] = total > 0 ? counts[i][j] / total : (i == j ? 1 : 0);
        }
    }
    return e;
}

std::vector<double> correct_ages(const AgeingError& e, std::span<const double> observed) {
    std::size_t n = e.p.size();
    if (observed.size() != n) {
        throw InputError("the age composition has " + std::to_string(observed.size()) +
                         " ages where the ageing error matrix has " + std::to_string(n));
    }
    double total = 0;
    for (double v : observed) {
        total += v;
    }
    // observed_j = sum_i true_i p[i][j]; solve for true by least squares on the transpose.
    Matrix pt(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            pt(j, i) = e.p[i][j];
        }
    }
    std::vector<double> truth;
    try {
        truth = least_squares(pt, observed);
    } catch (const EstimateError&) {
        throw EstimateError(
            "the ageing error matrix cannot be inverted: some ages are never "
            "told apart");
    }
    double kept = 0;
    for (double& v : truth) {
        v = std::max(v, 0.0);
        kept += v;
    }
    if (kept > 0) {
        for (double& v : truth) {
            v *= total / kept;
        }
    }
    return truth;
}

}  // namespace ow
