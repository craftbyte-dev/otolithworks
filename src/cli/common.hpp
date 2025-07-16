#pragma once

// What the commands share: their streams, how they read sheets and how they print limits.

#include <initializer_list>
#include <istream>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>

#include "args.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/stock.hpp"

namespace ow::cli {

/// The streams a command reads from and writes to.
struct Streams {
    std::istream& in;
    std::ostream& out;
};

/// Reads a sheet from a file, or from standard input for "-".
Sheet load_sheet(const std::string& path, Streams& io);

/// The column a command reads: the one named on the command line, or the first of the usual
/// names the sheet has.
std::size_t pick(const Sheet& s, const std::optional<std::string>& named,
                 std::initializer_list<std::string_view> usual, std::string_view what);

/// Takes --level, the confidence level of a command's limits; 0.95 when not given.
double level_of(Args& args);

/// A level as the column headings print it: "95%".
std::string percent(double level);

/// "otolithworks 0.2.0", which every JSON document carries so a file found later says what
/// wrote it.
std::string generator();

/// Warns about each key in the stock file that nothing read, which is usually a misspelling.
void warn_unused(const Stock& st, std::ostream& out);

}  // namespace ow::cli
