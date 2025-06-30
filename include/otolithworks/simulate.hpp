#pragma once

#include <cstdint>
#include <vector>

#include "otolithworks/age_matrix.hpp"
#include "otolithworks/stock.hpp"

namespace ow {

/// How an operating model fishes a stock and samples it. Knowing the truth behind data is the
/// only way to test whether an assessment can find it.
struct SimulationSetup {
    int first_year = 2000;
    /// F at full selection in each year, which sets how many years are simulated.
    std::vector<double> f;
    /// A survey's catchability, its lognormal CV and when in the year it fishes.
    double survey_q = 0.001;
    double survey_cv = 0.25;
    double survey_timing = 0.5;
    /// Fish measured from the catch each year to give its age composition.
    long catch_sample = 1000;
    /// Fish aged in the final year, with the spread of length at age and of weight at length.
    long aged_fish = 400;
    double length_cv = 0.1;
    double weight_cv = 0.08;
    std::uint64_t seed = 1;
};

/// One aged fish of the final year's sample.
struct SampledFish {
    int age = 0;
    double length = 0;
    double weight = 0;
    bool mature = false;
};

/// The truth and the data an operating model gives.
struct Simulation {
    AgeMatrix numbers;
    AgeMatrix f;
    /// The catch at age as sampling would estimate it: each year's true total split by a
    /// multinomial sample of its age composition.
    AgeMatrix catches;
    AgeMatrix survey;
    std::vector<double> ssb;
    std::vector<SampledFish> fish;
};

/// Runs the stock from the equilibrium of the first year's F, with the stock file's
/// recruitment, its sigma and its autocorrelation. Throws ow::InputError when the stock has no
/// recruitment, fewer than three years are asked for or an F is negative.
Simulation simulate(const Stock& stock, const SimulationSetup& setup);

}  // namespace ow
