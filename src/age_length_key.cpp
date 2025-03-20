#include "otolithworks/age_length_key.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

#include "otolithworks/error.hpp"

namespace ow {

int LengthClasses::index(double length) const {
    // A small allowance keeps 24.0 in the 24 class when it arrives as 23.999999999.
    return static_cast<int>(std::floor((length - start) / width + 1e-9));
}

double AgeComposition::total() const {
    double t = 0;
    for (double n : numbers) {
        t += n;
    }
    return t;
}

AgeLengthKey AgeLengthKey::build(std::span<const double> lengths, std::span<const int> ages,
                                 LengthClasses classes) {
    if (lengths.size() != ages.size()) {
        throw std::invalid_argument("lengths and ages must be equally long");
    }
    if (lengths.empty()) {
        throw EstimateError("an age-length key needs aged fish");
    }
    if (!(classes.width > 0)) {
        throw std::invalid_argument("length classes need a positive width");
    }
    AgeLengthKey k;
    k.classes_ = classes;
    int lo = k.classes_.index(lengths[0]);
    int hi = lo;
    int amin = ages[0];
    int amax = ages[0];
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        if (ages[i] < 0) {
            throw InputError("fish " + std::to_string(i + 1) + " has a negative age");
        }
        int c = k.classes_.index(lengths[i]);
        lo = std::min(lo, c);
        hi = std::max(hi, c);
        amin = std::min(amin, ages[i]);
        amax = std::max(amax, ages[i]);
    }
    k.first_ = lo;
    k.min_age_ = amin;
    k.counts_ =
        Matrix(static_cast<std::size_t>(hi - lo + 1), static_cast<std::size_t>(amax - amin + 1));
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        auto r = static_cast<std::size_t>(k.classes_.index(lengths[i]) - lo);
        auto c = static_cast<std::size_t>(ages[i] - amin);
        k.counts_(r, c) += 1;
    }
    return k;
}

double AgeLengthKey::aged(int index) const {
    if (index < first_ || index >= first_ + class_count()) {
        return 0;
    }
    double t = 0;
    for (std::size_t c = 0; c < counts_.cols(); ++c) {
        t += counts_(static_cast<std::size_t>(index - first_), c);
    }
    return t;
}

double AgeLengthKey::count(int index, int age) const {
    if (index < first_ || index >= first_ + class_count() || age < min_age_ || age > max_age()) {
        return 0;
    }
    return counts_(static_cast<std::size_t>(index - first_),
                   static_cast<std::size_t>(age - min_age_));
}

double AgeLengthKey::proportion(int index, int age) const {
    double n = aged(index);
    return n > 0 ? count(index, age) / n : 0;
}

int AgeLengthKey::key_for(int index, Gaps gaps) const {
    if (aged(index) > 0) {
        return index;
    }
    if (gaps == Gaps::leave) {
        return -1;
    }
    for (int d = 1; d <= class_count() + std::abs(index - first_); ++d) {
        if (aged(index - d) > 0) {
            return index - d;
        }
        if (aged(index + d) > 0) {
            return index + d;
        }
    }
    return -1;
}

AgeComposition AgeLengthKey::apply(std::span<const double> lengths, std::span<const double> numbers,
                                   Gaps gaps) const {
    if (!numbers.empty() && numbers.size() != lengths.size()) {
        throw std::invalid_argument("numbers must match the lengths they belong to");
    }
    std::map<int, double> by_class;
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        double n = numbers.empty() ? 1.0 : numbers[i];
        if (n < 0) {
            throw InputError("a number at length cannot be negative");
        }
        by_class[classes_.index(lengths[i])] += n;
    }
    AgeComposition out;
    out.min_age = min_age_;
    std::size_t ages = counts_.cols();
    out.numbers.assign(ages, 0);
    double keyed_total = 0;
    std::vector<std::pair<int, double>> used;
    for (const auto& [index, n] : by_class) {
        int key = key_for(index, gaps);
        if (key < 0) {
            out.unaged += n;
            out.gaps.push_back(classes_.lower(index));
            continue;
        }
        used.emplace_back(key, n);
        keyed_total += n;
        for (std::size_t a = 0; a < ages; ++a) {
            out.numbers[a] += n * proportion(key, min_age_ + static_cast<int>(a));
        }
    }
    out.proportions.assign(ages, 0);
    out.se.assign(ages, 0);
    if (keyed_total <= 0) {
        return out;
    }
    for (std::size_t a = 0; a < ages; ++a) {
        out.proportions[a] = out.numbers[a] / keyed_total;
    }
    // Two stage variance (Quinn and Deriso, 1999, eq. 8.6): the error of the proportions within
    // each class from the aged subsample, and that of the length composition itself.
    for (std::size_t a = 0; a < ages; ++a) {
        int age = min_age_ + static_cast<int>(a);
        double v = 0;
        for (const auto& [key, n] : used) {
            double l = n / keyed_total;
            double p = proportion(key, age);
            double m = aged(key);
            if (m > 1) {
                v += l * l * p * (1 - p) / (m - 1);
            }
            v += l * (p - out.proportions[a]) * (p - out.proportions[a]) / keyed_total;
        }
        out.se[a] = std::sqrt(v);
    }
    return out;
}

}  // namespace ow
