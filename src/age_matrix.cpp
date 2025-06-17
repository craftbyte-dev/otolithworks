#include "otolithworks/age_matrix.hpp"

#include <stdexcept>
#include <string>

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow {

AgeMatrix::AgeMatrix(int first_year, int first_age, std::size_t years, std::size_t ages,
                     bool plus_group, double fill)
    : first_year_(first_year),
      first_age_(first_age),
      plus_group_(plus_group),
      values_(years, ages, fill) {}

AgeMatrix AgeMatrix::from_sheet(const Sheet& sheet, double missing) {
    const auto& h = sheet.header();
    if (h.size() < 2) {
        throw InputError("an age matrix needs a year column and at least one age column");
    }
    if (column_key(h[0]) != "year") {
        throw InputError("the first column of an age matrix must be the year, not " + h[0]);
    }
    if (sheet.rows() == 0) {
        throw InputError("the age matrix has no years");
    }
    std::vector<int> ages;
    bool plus = false;
    for (std::size_t c = 1; c < h.size(); ++c) {
        std::string name(text::trim(h[c]));
        bool this_plus = !name.empty() && name.back() == '+';
        if (this_plus) {
            name.pop_back();
        }
        auto a = text::integer(name);
        if (!a) {
            throw InputError("column " + h[c] + " is not an age");
        }
        if (plus) {
            throw InputError("the plus group must be the last age");
        }
        if (!ages.empty() && *a != ages.back() + 1) {
            throw InputError("ages must run on without gaps, but " + h[c] + " follows " +
                             std::to_string(ages.back()));
        }
        ages.push_back(*a);
        plus = this_plus;
    }
    int first_year = sheet.integer(0, 0);
    AgeMatrix m(first_year, ages.front(), sheet.rows(), ages.size(), plus);
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        int year = sheet.integer(r, 0);
        if (year != first_year + static_cast<int>(r)) {
            throw InputError("years must follow one another; expected " +
                                 std::to_string(first_year + static_cast<int>(r)),
                             sheet.line(r));
        }
        for (std::size_t c = 1; c < h.size(); ++c) {
            auto given = sheet.maybe_number(r, c);
            double v = given.value_or(missing);
            if (given && v < 0) {
                throw InputError("age " + h[c] + " in " + std::to_string(year) + " is negative",
                                 sheet.line(r));
            }
            m.values_(r, c - 1) = v;
        }
    }
    return m;
}

AgeMatrix AgeMatrix::read(const std::filesystem::path& path, double missing) {
    try {
        return from_sheet(Sheet::read(path), missing);
    } catch (const InputError& e) {
        throw InputError(path.filename().string() + ": " + e.what());
    }
}

bool AgeMatrix::has(int year, int age) const {
    return year >= first_year_ && year <= last_year() && age >= first_age_ && age <= last_age();
}

double& AgeMatrix::at(int year, int age) {
    if (!has(year, age)) {
        throw std::out_of_range("no value for age " + std::to_string(age) + " in " +
                                std::to_string(year));
    }
    return values_(static_cast<std::size_t>(year - first_year_),
                   static_cast<std::size_t>(age - first_age_));
}

double AgeMatrix::at(int year, int age) const {
    if (!has(year, age)) {
        throw std::out_of_range("no value for age " + std::to_string(age) + " in " +
                                std::to_string(year));
    }
    return values_(static_cast<std::size_t>(year - first_year_),
                   static_cast<std::size_t>(age - first_age_));
}

std::vector<double> AgeMatrix::year(int y) const {
    std::vector<double> out;
    for (int a = first_age_; a <= last_age(); ++a) {
        out.push_back(at(y, a));
    }
    return out;
}

std::vector<double> AgeMatrix::age(int a) const {
    std::vector<double> out;
    for (int y = first_year_; y <= last_year(); ++y) {
        out.push_back(at(y, a));
    }
    return out;
}

std::vector<double> AgeMatrix::totals() const {
    std::vector<double> out;
    for (int y = first_year_; y <= last_year(); ++y) {
        double t = 0;
        for (int a = first_age_; a <= last_age(); ++a) {
            t += at(y, a);
        }
        out.push_back(t);
    }
    return out;
}

std::vector<double> AgeMatrix::totals(const AgeMatrix& weights) const {
    if (!same_shape(weights)) {
        throw InputError("the weights at age do not cover the same years and ages");
    }
    std::vector<double> out;
    for (int y = first_year_; y <= last_year(); ++y) {
        double t = 0;
        for (int a = first_age_; a <= last_age(); ++a) {
            t += at(y, a) * weights.at(y, a);
        }
        out.push_back(t);
    }
    return out;
}

AgeMatrix AgeMatrix::with_plus_group(int age, const AgeMatrix* numbers) const {
    if (age < first_age_ || age > last_age()) {
        throw InputError("a plus group at age " + std::to_string(age) + " lies outside ages " +
                         std::to_string(first_age_) + " to " + std::to_string(last_age()));
    }
    if (numbers && !same_shape(*numbers)) {
        throw InputError("the numbers that weight the plus group do not match the matrix");
    }
    AgeMatrix m(first_year_, first_age_, years(), static_cast<std::size_t>(age - first_age_ + 1),
                true);
    for (int y = first_year_; y <= last_year(); ++y) {
        for (int a = first_age_; a < age; ++a) {
            m.at(y, a) = at(y, a);
        }
        double total = 0;
        double weight = 0;
        for (int a = age; a <= last_age(); ++a) {
            double w = numbers ? numbers->at(y, a) : 1;
            total += at(y, a) * w;
            weight += w;
        }
        m.at(y, age) = numbers ? (weight > 0 ? total / weight : at(y, age)) : total;
    }
    return m;
}

AgeMatrix AgeMatrix::without_last(int n) const {
    if (n < 0 || static_cast<std::size_t>(n) >= years()) {
        throw std::invalid_argument("cannot drop that many years");
    }
    AgeMatrix m(first_year_, first_age_, years() - static_cast<std::size_t>(n), ages(),
                plus_group_);
    for (int y = first_year_; y <= m.last_year(); ++y) {
        for (int a = first_age_; a <= last_age(); ++a) {
            m.at(y, a) = at(y, a);
        }
    }
    return m;
}

bool AgeMatrix::same_shape(const AgeMatrix& o) const {
    return first_year_ == o.first_year_ && first_age_ == o.first_age_ && years() == o.years() &&
           ages() == o.ages();
}

void AgeMatrix::write(std::ostream& out, int decimals) const {
    out << "year";
    for (int a = first_age_; a <= last_age(); ++a) {
        out << ',' << a << (plus_group_ && a == last_age() ? "+" : "");
    }
    out << '\n';
    for (int y = first_year_; y <= last_year(); ++y) {
        out << y;
        for (int a = first_age_; a <= last_age(); ++a) {
            out << ',' << text::fixed(at(y, a), decimals);
        }
        out << '\n';
    }
}

}  // namespace ow

namespace ow {

std::vector<SopYear> sum_of_products(const AgeMatrix& catches, const AgeMatrix& weights,
                                     const std::vector<std::pair<int, double>>& landings,
                                     double units_per_tonne) {
    if (!catches.same_shape(weights)) {
        throw InputError("the catch weights do not cover the catch's years and ages");
    }
    std::vector<SopYear> out;
    for (const auto& [year, tonnes] : landings) {
        if (year < catches.first_year() || year > catches.last_year()) {
            throw InputError("landings are given for " + std::to_string(year) +
                             ", a year the catch at age does not have");
        }
        SopYear s;
        s.year = year;
        s.reported = tonnes;
        double products = 0;
        for (int a = catches.first_age(); a <= catches.last_age(); ++a) {
            products += catches.at(year, a) * weights.at(year, a);
        }
        s.computed = products / units_per_tonne;
        s.ratio = s.computed > 0 ? s.reported / s.computed : 1;
        out.push_back(s);
    }
    return out;
}

AgeMatrix sop_corrected(const AgeMatrix& catches, const std::vector<SopYear>& sop) {
    AgeMatrix m = catches;
    for (const auto& s : sop) {
        for (int a = m.first_age(); a <= m.last_age(); ++a) {
            m.at(s.year, a) *= s.ratio;
        }
    }
    return m;
}

}  // namespace ow
