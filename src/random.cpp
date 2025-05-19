#include "otolithworks/random.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ow {

namespace {

std::uint64_t splitmix(std::uint64_t& x) {
    std::uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

std::uint64_t rotl(std::uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

}  // namespace

Random::Random(std::uint64_t seed) {
    for (auto& s : s_) {
        s = splitmix(seed);
    }
}

std::uint64_t Random::next() {
    std::uint64_t result = rotl(s_[1] * 5, 7) * 9;
    std::uint64_t t = s_[1] << 17;
    s_[2] ^= s_[0];
    s_[3] ^= s_[1];
    s_[1] ^= s_[2];
    s_[0] ^= s_[3];
    s_[2] ^= t;
    s_[3] = rotl(s_[3], 45);
    return result;
}

double Random::uniform() {
    // The top 53 bits make a double in [0, 1) with every value equally likely.
    return static_cast<double>(next() >> 11) * 0x1.0p-53;
}

std::size_t Random::below(std::size_t n) {
    if (n == 0) {
        throw std::invalid_argument("cannot draw below zero");
    }
    return static_cast<std::size_t>(uniform() * static_cast<double>(n));
}

double Random::normal() {
    if (have_spare_) {
        have_spare_ = false;
        return spare_;
    }
    double u = 0;
    double v = 0;
    double s = 0;
    do {
        u = 2 * uniform() - 1;
        v = 2 * uniform() - 1;
        s = u * u + v * v;
    } while (s >= 1 || s == 0);
    double f = std::sqrt(-2 * std::log(s) / s);
    spare_ = v * f;
    have_spare_ = true;
    return u * f;
}

double Random::lognormal(double mu, double sigma) {
    return std::exp(normal(mu, sigma));
}

long Random::binomial(long n, double p) {
    if (n < 0 || !(p >= 0 && p <= 1)) {
        throw std::invalid_argument("a binomial needs n >= 0 and p between 0 and 1");
    }
    double var = static_cast<double>(n) * p * (1 - p);
    if (n <= 200 || var < 25) {
        long k = 0;
        for (long i = 0; i < n; ++i) {
            k += uniform() < p ? 1 : 0;
        }
        return k;
    }
    double x = std::round(normal(static_cast<double>(n) * p, std::sqrt(var)));
    return static_cast<long>(std::clamp(x, 0.0, static_cast<double>(n)));
}

long Random::poisson(double mean) {
    if (!(mean >= 0)) {
        throw std::invalid_argument("a Poisson mean cannot be negative");
    }
    if (mean < 30) {
        double limit = std::exp(-mean);
        double product = uniform();
        long k = 0;
        while (product > limit) {
            product *= uniform();
            ++k;
        }
        return k;
    }
    return static_cast<long>(std::max(0.0, std::round(normal(mean, std::sqrt(mean)))));
}

std::vector<long> Random::multinomial(long n, std::span<const double> probabilities) {
    double total = 0;
    for (double p : probabilities) {
        if (p < 0) {
            throw std::invalid_argument("probabilities cannot be negative");
        }
        total += p;
    }
    if (!(total > 0)) {
        throw std::invalid_argument("the probabilities sum to nothing");
    }
    // Conditional binomials: each category takes its share of what the earlier ones left.
    std::vector<long> out;
    long left = n;
    double rest = total;
    for (std::size_t i = 0; i < probabilities.size(); ++i) {
        if (i + 1 == probabilities.size()) {
            out.push_back(left);
            break;
        }
        double p = rest > 0 ? std::min(1.0, probabilities[i] / rest) : 0;
        long k = binomial(left, p);
        out.push_back(k);
        left -= k;
        rest -= probabilities[i];
    }
    return out;
}

}  // namespace ow
