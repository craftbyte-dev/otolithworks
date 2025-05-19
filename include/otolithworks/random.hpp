#pragma once

#include <cstdint>
#include <span>
#include <vector>

namespace ow {

/// A random number generator that gives the same draws from the same seed on every compiler
/// and platform, which the standard library's distributions do not promise. A projection or
/// simulation run again with its seed reproduces exactly. The engine is xoshiro256**, seeded
/// through splitmix64.
class Random {
  public:
    explicit Random(std::uint64_t seed);

    std::uint64_t next();

    /// Uniform on [0, 1).
    double uniform();
    /// A whole number from 0 to n - 1.
    std::size_t below(std::size_t n);
    /// Standard normal, by the polar method.
    double normal();
    double normal(double mean, double sd) { return mean + sd * normal(); }
    /// exp(normal(mu, sigma)).
    double lognormal(double mu, double sigma);
    /// The number of successes in n trials of chance p: by counting for small n and by a
    /// continuity corrected normal for large n p (1 - p).
    long binomial(long n, double p);
    /// Poisson with the given mean, by Knuth's product method below 30 and the normal above.
    long poisson(double mean);
    /// Counts in each category from n draws with the given probabilities, which are scaled to
    /// sum to one.
    std::vector<long> multinomial(long n, std::span<const double> probabilities);

  private:
    std::uint64_t s_[4];
    bool have_spare_ = false;
    double spare_ = 0;
};

}  // namespace ow
