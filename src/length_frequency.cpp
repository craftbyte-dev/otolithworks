#include "otolithworks/length_frequency.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "otolithworks/error.hpp"

namespace ow {

LengthFrequency::LengthFrequency(LengthClasses classes, int first, std::vector<double> counts)
    : classes_(classes), first_(first), counts_(std::move(counts)) {
    if (!(classes_.width > 0)) {
        throw std::invalid_argument("length classes need a positive width");
    }
    for (double c : counts_) {
        if (c < 0) {
            throw InputError("a length frequency cannot hold a negative count");
        }
    }
}

LengthFrequency LengthFrequency::tally(std::span<const double> lengths, LengthClasses classes,
                                       std::span<const double> weights) {
    if (lengths.empty()) {
        throw EstimateError("a length frequency needs measured fish");
    }
    if (!weights.empty() && weights.size() != lengths.size()) {
        throw std::invalid_argument("weights must match the lengths");
    }
    int lo = classes.index(lengths[0]);
    int hi = lo;
    for (double l : lengths) {
        lo = std::min(lo, classes.index(l));
        hi = std::max(hi, classes.index(l));
    }
    std::vector<double> counts(static_cast<std::size_t>(hi - lo + 1), 0);
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        counts[static_cast<std::size_t>(classes.index(lengths[i]) - lo)] +=
            weights.empty() ? 1.0 : weights[i];
    }
    return LengthFrequency(classes, lo, std::move(counts));
}

double LengthFrequency::at(int index) const {
    if (index < first_ || index > last()) {
        return 0;
    }
    return counts_[static_cast<std::size_t>(index - first_)];
}

double LengthFrequency::total() const {
    double t = 0;
    for (double c : counts_) {
        t += c;
    }
    return t;
}

double LengthFrequency::mean() const {
    double t = total();
    if (t <= 0) {
        throw EstimateError("an empty length frequency has no mean");
    }
    double s = 0;
    for (int i = first_; i <= last(); ++i) {
        s += at(i) * classes_.mid(i);
    }
    return s / t;
}

double LengthFrequency::sd() const {
    double t = total();
    if (t <= 1) {
        throw EstimateError("a standard deviation needs more than one fish");
    }
    double m = mean();
    double ss = 0;
    for (int i = first_; i <= last(); ++i) {
        double d = classes_.mid(i) - m;
        ss += at(i) * d * d;
    }
    return std::sqrt(ss / (t - 1));
}

double LengthFrequency::quantile(double p) const {
    if (!(p >= 0 && p <= 1)) {
        throw std::invalid_argument("a quantile's share runs from 0 to 1");
    }
    double t = total();
    if (t <= 0) {
        throw EstimateError("an empty length frequency has no quantiles");
    }
    double target = p * t;
    double below = 0;
    for (int i = first_; i <= last(); ++i) {
        double c = at(i);
        if (c > 0 && below + c >= target) {
            return classes_.lower(i) + classes_.width * (target - below) / c;
        }
        below += c;
    }
    return classes_.lower(last() + 1);
}

double LengthFrequency::share_above(double length) const {
    double t = total();
    if (t <= 0) {
        throw EstimateError("an empty length frequency has no shares");
    }
    double above = 0;
    for (int i = first_; i <= last(); ++i) {
        double lo = classes_.lower(i);
        double hi = classes_.lower(i + 1);
        if (lo >= length) {
            above += at(i);
        } else if (hi > length) {
            above += at(i) * (hi - length) / classes_.width;
        }
    }
    return above / t;
}

std::vector<double> LengthFrequency::modes(int window) const {
    if (window < 1 || window % 2 == 0) {
        throw std::invalid_argument("a smoothing window must be odd and positive");
    }
    int half = window / 2;
    std::vector<double> smooth;
    for (int i = first_; i <= last(); ++i) {
        double s = 0;
        for (int j = i - half; j <= i + half; ++j) {
            s += at(j);
        }
        smooth.push_back(s / window);
    }
    std::vector<double> out;
    std::size_t n = smooth.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (smooth[i] <= 0) {
            continue;
        }
        // A plateau counts once, at its first class, and only if it falls away on both sides.
        std::size_t j = i;
        while (j + 1 < n && smooth[j + 1] == smooth[i]) {
            ++j;
        }
        bool left = i == 0 || smooth[i - 1] < smooth[i];
        bool right = j + 1 == n || smooth[j + 1] < smooth[i];
        if (left && right) {
            out.push_back(classes_.lower(first_ + static_cast<int>(i)));
        }
        i = j;
    }
    return out;
}

LengthFrequency LengthFrequency::raised(double factor) const {
    if (!(factor >= 0)) {
        throw std::invalid_argument("a raising factor cannot be negative");
    }
    std::vector<double> c = counts_;
    for (double& v : c) {
        v *= factor;
    }
    return LengthFrequency(classes_, first_, std::move(c));
}

LengthFrequency LengthFrequency::operator+(const LengthFrequency& other) const {
    if (classes_.start != other.classes_.start || classes_.width != other.classes_.width) {
        throw std::invalid_argument("frequencies on different length classes cannot be added");
    }
    int lo = std::min(first_, other.first_);
    int hi = std::max(last(), other.last());
    std::vector<double> c;
    for (int i = lo; i <= hi; ++i) {
        c.push_back(at(i) + other.at(i));
    }
    return LengthFrequency(classes_, lo, std::move(c));
}

std::vector<double> LengthFrequency::mids() const {
    std::vector<double> out;
    for (int i = first_; i <= last(); ++i) {
        out.push_back(classes_.mid(i));
    }
    return out;
}

double raising_factor(double sample_weight, double landed_weight) {
    if (!(sample_weight > 0)) {
        throw InputError("a sample needs a positive weight to be raised");
    }
    if (landed_weight < sample_weight) {
        throw InputError("the landing weighs less than the sample taken from it");
    }
    return landed_weight / sample_weight;
}

}  // namespace ow
