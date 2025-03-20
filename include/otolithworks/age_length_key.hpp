#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "otolithworks/matrix.hpp"

namespace ow {

/// Length classes of equal width, each holding lengths from its lower bound up to but not
/// including the next: with width 1 and start 0, a fish of 23.9 cm is in the 23 cm class.
struct LengthClasses {
    double start = 0;
    double width = 1;

    /// The class a length falls in, counted from `start`; negative below it.
    int index(double length) const;
    double lower(int index) const { return start + width * index; }
    double mid(int index) const { return lower(index) + width / 2; }
};

/// What to do with a length class that was measured but has no aged fish.
enum class Gaps {
    /// Leave its fish out of the age composition and report them.
    leave,
    /// Age them by the nearest class that has aged fish, the shorter one on a tie.
    nearest,
};

/// Numbers at age from applying a key, with what could not be aged.
struct AgeComposition {
    int min_age = 0;
    /// Numbers at each age from min_age.
    std::vector<double> numbers;
    /// The proportion at each age and its standard error, treating the length sample and the
    /// aged subsample as two stages of random sampling.
    std::vector<double> proportions;
    std::vector<double> se;
    /// Fish in length classes the key could not age.
    double unaged = 0;
    /// Those classes, by their lower bound.
    std::vector<double> gaps;

    double total() const;
};

/// An age-length key: the proportion at each age among the aged fish of each length class.
class AgeLengthKey {
  public:
    /// Builds the key from fish with both a length and an age. Throws ow::EstimateError when
    /// no fish are given and ow::InputError for a negative age.
    static AgeLengthKey build(std::span<const double> lengths, std::span<const int> ages,
                              LengthClasses classes);

    const LengthClasses& classes() const { return classes_; }
    int min_age() const { return min_age_; }
    int max_age() const { return min_age_ + static_cast<int>(counts_.cols()) - 1; }
    int first_class() const { return first_; }
    int class_count() const { return static_cast<int>(counts_.rows()); }

    /// Aged fish in a length class (by index) and of an age within it.
    double aged(int index) const;
    double count(int index, int age) const;

    /// The proportion of a class's aged fish that are of `age`; zero for a class with none.
    double proportion(int index, int age) const;

    /// Ages a length sample, given as the lengths of the fish measured, or as numbers at each
    /// length when `numbers` is given alongside (raised catch numbers, say).
    AgeComposition apply(std::span<const double> lengths, std::span<const double> numbers = {},
                         Gaps gaps = Gaps::leave) const;

  private:
    LengthClasses classes_;
    int first_ = 0;
    int min_age_ = 0;
    /// Aged fish by class (rows from first_) and age (columns from min_age_).
    Matrix counts_;

    /// The class whose proportions age the fish of `index`, or -1 for none.
    int key_for(int index, Gaps gaps) const;
};

}  // namespace ow
