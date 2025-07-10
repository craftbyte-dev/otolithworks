#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace ow {

/// The ages two or more readers gave the same otoliths: `ages[f][r]` is reader r's age for
/// fish f. Every fish must have a reading from every reader.
using Readings = std::vector<std::vector<int>>;

/// How closely readers agree, by the measures exchange programmes quote.
struct Precision {
    std::size_t fish = 0;
    /// Fish read the same by every reader, and within one year of each other.
    double exact = 0;
    double within_one = 0;
    /// Beamish and Fournier's average percent error and Chang's mean coefficient of variation,
    /// over the fish whose mean age is above zero. A CV under about 5% is usual for otoliths
    /// of moderately long lived species.
    double ape = 0;
    double cv = 0;
};

/// Throws ow::EstimateError with no fish or fewer than two readers, and ow::InputError when the
/// readers differ in number between fish or an age is negative.
Precision precision(const Readings& ages);

/// Precision among the otoliths whose mean age rounds to each age, since readers usually agree
/// less on old fish, whose outer annuli crowd together at the edge.
struct AgePrecision {
    int age = 0;
    std::size_t fish = 0;
    double exact = 0;
    double cv = 0;
};
std::vector<AgePrecision> precision_by_age(const Readings& ages);

/// Chang's index of precision D, the mean CV divided by the square root of the readers: the
/// error of the mean age rather than of a single reading.
double chang_d(const Precision& p, std::size_t readers);

/// One row of an age bias table: the otoliths reader one put at `age`, and what reader two
/// made of them.
struct BiasRow {
    int age = 0;
    std::size_t n = 0;
    double mean = 0;
    double se = 0;
    /// Student's t test of reader two's mean against `age`, two sided; 1 when it cannot be made.
    double p = 1;
};

/// The age bias table of reader two against reader one.
std::vector<BiasRow> bias_table(std::span<const int> one, std::span<const int> two);

/// A test of symmetry in the table of paired readings: if neither reader is biased, fish read
/// i by one and j by two should be as common as the reverse.
struct Symmetry {
    double chi_square = 0;
    int df = 0;
    double p = 1;
};

/// Bowker's test, cell by cell off the diagonal.
Symmetry bowker(std::span<const int> one, std::span<const int> two);

/// Evans and Hoenig's test, pooling the cells by their distance from the diagonal, which keeps
/// its power when the table is sparse.
Symmetry evans_hoenig(std::span<const int> one, std::span<const int> two);

/// How often an otolith of each true age is read as each age, from readings of a reference
/// set whose ages are known or agreed by an expert panel: `p[i][j]` is the chance that a fish
/// of age `first + i` is read as `first + j`.
struct AgeingError {
    int first = 0;
    std::vector<std::vector<double>> p;

    int last() const { return first + static_cast<int>(p.size()) - 1; }

    /// The chance of reading `age` correctly.
    double accuracy(int age) const;
};

/// Builds the matrix from pairs of reference ages and a reader's ages. Ages read outside the
/// reference range are counted at its ends. A true age with no reference fish is taken as
/// always read correctly. Throws ow::EstimateError with no pairs.
AgeingError ageing_error(std::span<const int> reference, std::span<const int> reader);

/// What the reader's age composition would be if every fish had been aged correctly: the
/// solution of observed = P' true by least squares, held to no negative numbers and the same
/// total. Throws ow::InputError when the composition's length does not match the matrix.
std::vector<double> correct_ages(const AgeingError& e, std::span<const double> observed);

}  // namespace ow
