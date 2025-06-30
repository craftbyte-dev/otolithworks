#pragma once

#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include "otolithworks/ini.hpp"
#include "otolithworks/per_recruit.hpp"
#include "otolithworks/recruitment.hpp"
#include "otolithworks/units.hpp"

namespace ow {

/// A stock as its file describes it: the biology, the age schedule the models run on, and how
/// recruitment answers to the spawning stock.
struct Stock {
    std::string name;
    Biology biology;
    /// The schedule from the biology, with any table at age from the file in place of the
    /// value the growth curve and ogives would give.
    AgeSchedule schedule;
    std::optional<StockRecruit> recruitment;
    /// The sigma of log recruitment about the relation, for stochastic projections.
    double recruitment_sigma = 0;
    /// Their lag one autocorrelation.
    double recruitment_rho = 0;
    /// The ages F-bar is averaged over.
    int fbar_from = 0;
    int fbar_to = 0;
    std::optional<double> max_age;
    /// The units of lengths (Linf and the ogives), weights (the length weight relation and the
    /// tables at age) and numbers (catches and recruitment). By default cm, g and thousands.
    units::Length length_unit = units::Length::cm;
    units::Weight weight_unit = units::Weight::g;
    units::Count count = units::Count::thousands;

    /// Tonnes in a sum of numbers times weights in the stock's units.
    double tonnes(double numbers_times_weight) const;
    /// Linf in centimetres, as the empirical estimators of M want it.
    double linf_cm() const;
    /// Keys in the file nothing read, as Ini::unused reports them.
    std::vector<std::string> unused;
};

/// Reads a stock from an INI file's sections: [stock], [growth], [length weight],
/// [maturity], [selectivity], [mortality], [recruitment] and [at age]. Throws ow::InputError
/// for a value missing or out of range.
Stock load_stock(const Ini& ini);
Stock read_stock(const std::filesystem::path& path);

}  // namespace ow
