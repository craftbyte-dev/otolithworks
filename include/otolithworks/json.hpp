#pragma once

#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace ow {

/// Writes JSON as it goes, two spaces an indent, for the --json output of the commands. Keys
/// and values must alternate inside an object; a misuse throws std::logic_error, since it is a
/// mistake in the program rather than in anyone's data.
class JsonWriter {
  public:
    explicit JsonWriter(std::ostream& out) : out_(out) {}
    ~JsonWriter() = default;
    JsonWriter(const JsonWriter&) = delete;
    JsonWriter& operator=(const JsonWriter&) = delete;

    JsonWriter& begin_object();
    JsonWriter& end_object();
    JsonWriter& begin_array();
    JsonWriter& end_array();

    JsonWriter& key(std::string_view k);

    JsonWriter& value(std::string_view s);
    JsonWriter& value(const char* s) { return value(std::string_view(s)); }
    /// A number; one that is not finite is written as null.
    JsonWriter& value(double v);
    JsonWriter& value(int v);
    JsonWriter& value(bool v);
    JsonWriter& null();

    /// An array of numbers on one line.
    JsonWriter& numbers(std::span<const double> values);

    /// Ends the document with a newline; throws std::logic_error when something is still open.
    void finish();

  private:
    enum class Scope { object, array };
    struct Level {
        Scope scope;
        bool empty = true;
        bool want_value = false;
    };

    void before_value();
    void newline();

    std::ostream& out_;
    std::vector<Level> stack_;
    bool done_ = false;
};

/// A string with JSON's escapes.
std::string json_quote(std::string_view s);

}  // namespace ow
