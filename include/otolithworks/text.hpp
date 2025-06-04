#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

/// Small string helpers shared by the readers. None of them depend on the C locale, so a sheet
/// reads the same on a machine set to a language that writes a decimal comma.
namespace ow::text {

/// The view without leading and trailing spaces, tabs, carriage returns and newlines.
std::string_view trim(std::string_view s);

/// The line up to a '#' that starts a comment, trimmed. A '#' must be at the start of the line
/// or follow a space to start a comment, so a tag number such as "T#4471" survives.
std::string_view strip_comment(std::string_view line);

/// The whitespace separated fields of a line.
std::vector<std::string_view> fields(std::string_view s);

/// The pieces between separators, each trimmed. An empty input gives no pieces.
std::vector<std::string_view> split(std::string_view s, char separator);

/// ASCII case-insensitive equality.
bool iequals(std::string_view a, std::string_view b);

/// True when `s` begins with `prefix`, ignoring ASCII case.
bool istarts_with(std::string_view s, std::string_view prefix);

std::string lower(std::string_view s);
std::string upper(std::string_view s);

/// A finite decimal number filling the whole field, such as "12", "-3.5" or "1e3".
/// Hexadecimal, infinities, NaN, commas and trailing text are all refused.
std::optional<double> number(std::string_view s);

/// A whole number filling the whole field.
std::optional<int> integer(std::string_view s);

/// A number written for a person to read: the shortest of up to `places` decimals that keeps
/// the value, with no trailing zeros and no "-0".
std::string format(double value, int places);

/// A number to exactly `places` decimals, as a table column wants it.
std::string fixed(double value, int places);

/// A number to `digits` significant figures, switching to an exponent for the very large and
/// very small, as parameters whose size depends on the data's units want it.
std::string significant(double value, int digits);

}  // namespace ow::text
