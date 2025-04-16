#pragma once

#include <optional>
#include <ostream>
#include <string>
#include <vector>

namespace ow {

/// A plain text table with a header row and columns padded to their widest cell.
class Table {
  public:
    enum class Align { left, right };

    Table& column(std::string header, Align align = Align::right);

    /// Adds a row. A row shorter than the header is padded with empty cells; a longer one is an
    /// error in the caller and throws std::logic_error.
    Table& row(std::vector<std::string> cells);

    std::size_t rows() const noexcept { return rows_.size(); }
    std::size_t columns() const noexcept { return headers_.size(); }

    /// Prints the header, a rule and the rows, each line indented and without trailing spaces.
    void print(std::ostream& out, int indent = 2) const;

    /// Prints the header and rows as comma separated values, quoting a cell that holds a comma,
    /// a quote, a line break or space at either end.
    void print_csv(std::ostream& out) const;

  private:
    std::vector<std::string> headers_;
    std::vector<Align> aligns_;
    std::vector<std::vector<std::string>> rows_;
};

/// A number to a fixed count of decimals, or "-" when there is none.
std::string fixed_or_dash(const std::optional<double>& value, int decimals);

}  // namespace ow
