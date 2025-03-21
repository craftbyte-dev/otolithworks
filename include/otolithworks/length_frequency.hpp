#pragma once

#include <span>
#include <vector>

#include "otolithworks/age_length_key.hpp"

namespace ow {

/// Numbers of fish in each length class over a run of classes with no gaps, as a measuring
/// board's tally or a raised market sample gives them.
class LengthFrequency {
  public:
    LengthFrequency(LengthClasses classes, int first, std::vector<double> counts);

    /// Tallies measured lengths, each counting `weights[i]` fish when weights are given (a
    /// subsample raising factor, say). Throws ow::EstimateError when no fish are given.
    static LengthFrequency tally(std::span<const double> lengths, LengthClasses classes,
                                 std::span<const double> weights = {});

    const LengthClasses& classes() const { return classes_; }
    int first() const { return first_; }
    int last() const { return first_ + static_cast<int>(counts_.size()) - 1; }
    const std::vector<double>& counts() const { return counts_; }

    /// Fish in a class, zero outside the run.
    double at(int index) const;
    double total() const;

    /// The mean and standard deviation, taking every fish at its class's mid point.
    double mean() const;
    double sd() const;

    /// The length below which a share `p` of the fish lie, interpolating within a class.
    double quantile(double p) const;

    /// The share of fish at or above a length, such as a minimum landing size; the class the
    /// length falls in is split in proportion to where the length falls.
    double share_above(double length) const;

    /// The lower bounds of the classes where the counts, smoothed by a running mean over
    /// `window` classes, peak: the cohorts a length sample shows before any fish is aged.
    std::vector<double> modes(int window = 3) const;

    /// Every count multiplied by `factor`: a sample raised to the landing it came from.
    LengthFrequency raised(double factor) const;

    /// The sum of two frequencies on the same classes, such as the market samples of a quarter.
    LengthFrequency operator+(const LengthFrequency& other) const;

    /// The lengths and numbers of each class, as an age-length key applies them.
    std::vector<double> mids() const;

  private:
    LengthClasses classes_;
    int first_ = 0;
    std::vector<double> counts_;
};

/// The factor that raises a sample to its landing: landed weight over sampled weight.
double raising_factor(double sample_weight, double landed_weight);

}  // namespace ow
