#pragma once

#include <filesystem>
#include <ostream>
#include <utility>
#include <vector>

#include "otolithworks/matrix.hpp"
#include "otolithworks/sheet.hpp"

namespace ow {

/// Values by year and age, as catch at age, weights at age or a survey's index at age are
/// tabulated: one row a year, one column an age. The last age may be a plus group.
class AgeMatrix {
  public:
    AgeMatrix() = default;
    AgeMatrix(int first_year, int first_age, std::size_t years, std::size_t ages, bool plus_group,
              double fill = 0);

    /// Reads a sheet whose first column is the year and whose other columns are named by
    /// their age ("1", "2" ... and "10+" for a plus group). Ages must run on without gaps and
    /// years must follow one another. Blank cells read as `missing`. Throws ow::InputError.
    static AgeMatrix from_sheet(const Sheet& sheet, double missing = 0);
    static AgeMatrix read(const std::filesystem::path& path, double missing = 0);

    int first_year() const { return first_year_; }
    int last_year() const { return first_year_ + static_cast<int>(values_.rows()) - 1; }
    int first_age() const { return first_age_; }
    int last_age() const { return first_age_ + static_cast<int>(values_.cols()) - 1; }
    std::size_t years() const { return values_.rows(); }
    std::size_t ages() const { return values_.cols(); }
    bool plus_group() const { return plus_group_; }

    double& at(int year, int age);
    double at(int year, int age) const;
    bool has(int year, int age) const;

    /// One year's values across the ages.
    std::vector<double> year(int y) const;
    /// One age's values across the years.
    std::vector<double> age(int a) const;

    /// The sum over ages of each year, as a total catch in numbers; with weights, the sum of
    /// numbers times weight, as a catch in weight.
    std::vector<double> totals() const;
    std::vector<double> totals(const AgeMatrix& weights) const;

    /// The matrix with a plus group at `age`: the values of that age and every older one
    /// summed, as catch numbers are; or, given the numbers they belong to, averaged with those
    /// numbers as weights, as mean weights at age are. Throws ow::InputError for an age
    /// outside the matrix.
    AgeMatrix with_plus_group(int age, const AgeMatrix* numbers = nullptr) const;

    /// The matrix without its last `n` years, for a retrospective run.
    AgeMatrix without_last(int n) const;

    /// The same years and ages as another matrix, so the two can be used together.
    bool same_shape(const AgeMatrix& other) const;

    /// Writes the matrix as a sheet from_sheet reads back.
    void write(std::ostream& out, int decimals) const;

  private:
    int first_year_ = 0;
    int first_age_ = 0;
    bool plus_group_ = false;
    Matrix values_;
};

/// The sum of products check of a catch at age: reported landings in each year over the sum of
/// catch numbers times catch weights, which should be close to one. `units_per_tonne` turns
/// tonnes into the units of numbers times weights. Throws ow::InputError for a year of
/// landings the catch does not have.
struct SopYear {
    int year = 0;
    double reported = 0;
    double computed = 0;
    double ratio = 1;
};
std::vector<SopYear> sum_of_products(const AgeMatrix& catches, const AgeMatrix& weights,
                                     const std::vector<std::pair<int, double>>& landings,
                                     double units_per_tonne);

/// The catch numbers scaled in each year by its sum of products ratio, so the catch at age
/// adds up to the landings reported.
AgeMatrix sop_corrected(const AgeMatrix& catches, const std::vector<SopYear>& sop);

}  // namespace ow
