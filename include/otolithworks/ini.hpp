#pragma once

#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace ow {

/// A settings file of `[section]` headers and `key = value` lines, as stock files are written.
/// Keys and section names are matched without regard to case, and with spaces, hyphens and
/// underscores alike. Every value read is marked, so that a misspelt key can be reported
/// rather than silently ignored.
class Ini {
  public:
    struct Entry {
        std::string key;
        std::string value;
        int line = 0;
        mutable bool used = false;
    };

    struct Section {
        /// The header as written, such as "fleet trawl".
        std::string name;
        int line = 0;
        std::vector<Entry> entries;

        /// What follows the first word of the header: "trawl" for "[fleet trawl]".
        std::string label() const;
    };

    /// Throws ow::InputError, with the line, for a line outside any section, a line with no
    /// '=', an empty key, a key given twice in one section or a section given twice.
    static Ini parse(std::string_view text);
    static Ini read(const std::filesystem::path& path);

    const std::vector<Section>& sections() const { return sections_; }

    /// The section with this name, if there is one.
    const Section* section(std::string_view name) const;

    /// Every section whose header starts with the word `kind`, such as each "[fleet NAME]".
    std::vector<const Section*> sections_of(std::string_view kind) const;

    /// The text of a key, marking it used.
    std::optional<std::string> text(std::string_view section, std::string_view key) const;
    static std::optional<std::string> text(const Section& s, std::string_view key);

    /// A key that must be a number when it is present. Throws ow::InputError with the line.
    static std::optional<double> number(const Section& s, std::string_view key);
    std::optional<double> number(std::string_view section, std::string_view key) const;

    /// A number that must be there. Throws ow::InputError naming the section and key.
    static double need(const Section& s, std::string_view key);

    /// A list of numbers separated by commas or spaces, such as a row of weights at age.
    static std::optional<std::vector<double>> numbers(const Section& s, std::string_view key);

    /// "yes", "no", "true", "false", "on" or "off".
    static std::optional<bool> flag(const Section& s, std::string_view key);

    /// The keys no one read, as "line 12: [stock] linfx".
    std::vector<std::string> unused() const;

  private:
    std::vector<Section> sections_;
};

}  // namespace ow
