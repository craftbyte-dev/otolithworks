#pragma once

#include <cstddef>
#include <filesystem>
#include <initializer_list>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace ow {

/// The whole of a text file. Throws ow::InputError when it cannot be opened.
std::string read_file(const std::filesystem::path& path);

/// A table read from a comma separated sheet whose first row names the columns, as a
/// laboratory's spreadsheet exports it. Blank lines and lines starting '#' are skipped, fields
/// may be double quoted to hold commas, and a byte order mark left by a spreadsheet is dropped.
///
/// Column names are matched without regard to case, and a space, a hyphen and an underscore are
/// the same, so "Total length", "total_length" and "TOTAL-LENGTH" all name one column.
class Sheet {
  public:
    /// Throws ow::InputError, with the line, for a quote that is never closed, a row longer
    /// than the header or a header that names a column twice.
    static Sheet parse(std::string_view text);

    static Sheet read(const std::filesystem::path& path);

    std::size_t rows() const { return rows_.size(); }
    const std::vector<std::string>& header() const { return header_; }

    /// The first of `names` the header has, as a column index.
    std::optional<std::size_t> column(std::initializer_list<std::string_view> names) const;

    /// As column(), but throws ow::InputError naming `what` when none of the names is there.
    std::size_t need(std::initializer_list<std::string_view> names, std::string_view what) const;

    /// The trimmed text of a cell; a row shorter than the header reads blank at its end.
    std::string_view cell(std::size_t row, std::size_t column) const;

    /// The file line a row was read from, for messages.
    int line(std::size_t row) const { return lines_.at(row); }

    /// A cell that must be a number. Throws ow::InputError with the line and the column name.
    double number(std::size_t row, std::size_t column) const;

    /// A cell that may be blank. Throws ow::InputError when it holds anything but a number.
    std::optional<double> maybe_number(std::size_t row, std::size_t column) const;

    /// A cell that must be a whole number.
    int integer(std::size_t row, std::size_t column) const;

    /// The file the sheet was read from, which its errors name; empty for standard input.
    const std::string& source() const { return source_; }

  private:
    std::string source_;
    std::vector<std::string> header_;
    std::vector<std::vector<std::string>> rows_;
    std::vector<int> lines_;
};

/// A column name as the matching compares it: lower case, with spaces and hyphens read as
/// underscores and the ends trimmed.
std::string column_key(std::string_view name);

}  // namespace ow
