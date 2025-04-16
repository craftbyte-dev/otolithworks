#pragma once

#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ow::cli {

/// A command line that cannot be run as given. The message is shown with the command's usage.
class UsageError : public std::runtime_error {
  public:
    using std::runtime_error::runtime_error;
};

/// The words after the command name. Options are taken out as a command asks for them, and
/// finish() then refuses anything that looks like an option no one asked for.
class Args {
  public:
    explicit Args(std::vector<std::string> words) : words_(std::move(words)) {}

    /// Takes "--name value" or "--name=value". Throws UsageError when the value is missing.
    std::optional<std::string> option(std::string_view name);

    /// Takes an option that must be a number.
    std::optional<double> number(std::string_view name);

    /// Takes "--name" on its own.
    bool flag(std::string_view name);

    /// The words left once the options are taken. Throws UsageError for an option that no one
    /// asked for or when the count is not what the command takes.
    std::vector<std::string> finish(std::size_t least, std::size_t most);

  private:
    std::vector<std::string> words_;
};

}  // namespace ow::cli
