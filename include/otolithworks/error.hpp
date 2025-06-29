#pragma once

#include <stdexcept>
#include <string>

namespace ow {

/// Input that cannot be understood: a sample sheet, a catch matrix, a stock file or a value on the
/// command line. When the input came from a file the error carries the line it was read from,
/// and the file's name once a reader knows it.
class InputError : public std::runtime_error {
  public:
    explicit InputError(const std::string& message, int line = 0, const std::string& source = "")
        : std::runtime_error(compose(message, line, source)),
          detail_(message),
          line_(line),
          source_(source) {}

    /// The line the input came from, or 0 when it did not come from a file.
    int line() const noexcept { return line_; }

    /// The message without the file and line.
    const std::string& detail() const noexcept { return detail_; }

    /// The file the input came from, when it is known.
    const std::string& source() const noexcept { return source_; }

    /// The same error, now known to have come from `source`. One that already names its file
    /// keeps the name it has.
    InputError from(const std::string& source) const {
        return InputError(detail_, line_, source_.empty() ? source : source_);
    }

  private:
    static std::string compose(const std::string& message, int line, const std::string& source) {
        std::string where = source;
        if (line > 0) {
            where += (where.empty() ? "line " : ", line ") + std::to_string(line);
        }
        return where.empty() ? message : where + ": " + message;
    }

    std::string detail_;
    int line_;
    std::string source_;
};

/// Data that reads correctly but cannot support the estimate asked of it: too few fish aged, a
/// catch curve with one point on its descending limb, or a fit that does not settle.
class EstimateError : public std::runtime_error {
  public:
    explicit EstimateError(const std::string& message) : std::runtime_error(message) {}
};

}  // namespace ow
