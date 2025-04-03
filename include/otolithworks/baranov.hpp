#pragma once

#include <span>
#include <vector>

/// Baranov's catch equation and the ways an age-structured assessment solves it.
namespace ow::baranov {

/// The catch taken in a year from `n` fish under fishing mortality `f` and natural mortality
/// `m`, both instantaneous rates a year: C = F / (F + M) N (1 - exp(-(F + M))).
double catch_from(double n, double f, double m);

/// The fish left at the end of the year.
double survivors(double n, double f, double m);

/// The F that takes `c` fish from `n` in a year. Throws ow::EstimateError when the catch is as
/// large as the fish there were, which no F can take.
double f_for_catch(double c, double n, double m);

/// Working backwards as a VPA does: the F in a year that left `n_next` fish after a catch of
/// `c`, solving C = F / (F + M) N' (exp(F + M) - 1) exactly. A zero catch gives a zero F.
double f_backward(double c, double n_next, double m);

/// The fish at the start of the year that left `n_next` after a catch of `c`.
double n_backward(double c, double n_next, double m);

/// Pope's approximation to n_backward, taking the whole catch in the middle of the year:
/// N = N' exp(M) + C exp(M / 2). Within a few per cent while F + M stays below about 1.2.
double n_pope(double c, double n_next, double m);

/// The fish in a plus group at the start of the year from its catch and an F it is assumed to
/// share with the age below: N = C Z / (F (1 - exp(-Z))).
double plus_group_n(double c_plus, double f_plus, double m);

/// The mean F over ages `from` to `to`, where `f[0]` is the F at age `first_age`.
double mean_f(std::span<const double> f, int first_age, int from, int to);

}  // namespace ow::baranov
