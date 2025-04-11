#include "otolithworks/ini.hpp"

#include "otolithworks/error.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/text.hpp"

namespace ow {

namespace {

const Ini::Entry* find(const Ini::Section& s, std::string_view key) {
    auto k = column_key(key);
    for (const auto& e : s.entries) {
        if (column_key(e.key) == k) {
            e.used = true;
            return &e;
        }
    }
    return nullptr;
}

}  // namespace

std::string Ini::Section::label() const {
    auto space = name.find(' ');
    return space == std::string::npos ? std::string() : std::string(text::trim(name.substr(space)));
}

Ini Ini::parse(std::string_view input) {
    Ini ini;
    int number = 0;
    std::size_t start = 0;
    while (start <= input.size()) {
        auto end = input.find('\n', start);
        if (end == std::string_view::npos) {
            end = input.size();
        }
        auto line = text::strip_comment(input.substr(start, end - start));
        ++number;
        start = end + 1;
        if (line.empty()) {
            continue;
        }
        if (line.front() == '[') {
            if (line.back() != ']') {
                throw InputError("a section header must end with ]", number);
            }
            std::string name(text::trim(line.substr(1, line.size() - 2)));
            // Collapse runs of spaces so "[fleet   trawl]" and "[fleet trawl]" are one name.
            std::string tidy;
            for (auto f : text::fields(name)) {
                tidy += (tidy.empty() ? "" : " ") + std::string(f);
            }
            if (tidy.empty()) {
                throw InputError("a section needs a name", number);
            }
            for (const auto& s : ini.sections_) {
                if (column_key(s.name) == column_key(tidy)) {
                    throw InputError("section [" + tidy + "] is given twice", number);
                }
            }
            ini.sections_.push_back({tidy, number, {}});
            continue;
        }
        if (ini.sections_.empty()) {
            throw InputError("a setting comes before any [section]", number);
        }
        auto eq = line.find('=');
        if (eq == std::string_view::npos) {
            throw InputError("expected key = value", number);
        }
        std::string key(text::trim(line.substr(0, eq)));
        std::string value(text::trim(line.substr(eq + 1)));
        if (key.empty()) {
            throw InputError("a setting needs a key before its =", number);
        }
        auto& section = ini.sections_.back();
        for (const auto& e : section.entries) {
            if (column_key(e.key) == column_key(key)) {
                throw InputError(key + " is given twice in [" + section.name + "]", number);
            }
        }
        section.entries.push_back({key, value, number});
    }
    return ini;
}

Ini Ini::read(const std::filesystem::path& path) {
    return parse(read_file(path));
}

const Ini::Section* Ini::section(std::string_view name) const {
    auto k = column_key(name);
    for (const auto& s : sections_) {
        if (column_key(s.name) == k) {
            return &s;
        }
    }
    return nullptr;
}

std::vector<const Ini::Section*> Ini::sections_of(std::string_view kind) const {
    std::vector<const Section*> out;
    auto k = column_key(kind);
    for (const auto& s : sections_) {
        auto first = text::fields(s.name).front();
        if (column_key(first) == k) {
            out.push_back(&s);
        }
    }
    return out;
}

std::optional<std::string> Ini::text(std::string_view section, std::string_view key) const {
    const auto* s = this->section(section);
    return s ? text(*s, key) : std::nullopt;
}

std::optional<std::string> Ini::text(const Section& s, std::string_view key) {
    const auto* e = find(s, key);
    return e ? std::optional<std::string>(e->value) : std::nullopt;
}

std::optional<double> Ini::number(const Section& s, std::string_view key) {
    const auto* e = find(s, key);
    if (!e) {
        return std::nullopt;
    }
    auto v = text::number(e->value);
    if (!v) {
        throw InputError("[" + s.name + "] " + e->key + " is not a number: " + e->value, e->line);
    }
    return v;
}

std::optional<double> Ini::number(std::string_view section, std::string_view key) const {
    const auto* s = this->section(section);
    return s ? number(*s, key) : std::nullopt;
}

double Ini::need(const Section& s, std::string_view key) {
    auto v = number(s, key);
    if (!v) {
        throw InputError("[" + s.name + "] needs " + std::string(key), s.line);
    }
    return *v;
}

std::optional<std::vector<double>> Ini::numbers(const Section& s, std::string_view key) {
    const auto* e = find(s, key);
    if (!e) {
        return std::nullopt;
    }
    std::string spaced = e->value;
    for (char& c : spaced) {
        if (c == ',') {
            c = ' ';
        }
    }
    std::vector<double> out;
    for (auto f : text::fields(spaced)) {
        auto v = text::number(f);
        if (!v) {
            throw InputError("[" + s.name + "] " + e->key + " holds " + std::string(f) +
                                 ", which is not a number",
                             e->line);
        }
        out.push_back(*v);
    }
    return out;
}

std::optional<bool> Ini::flag(const Section& s, std::string_view key) {
    const auto* e = find(s, key);
    if (!e) {
        return std::nullopt;
    }
    auto v = text::lower(e->value);
    if (v == "yes" || v == "true" || v == "on") {
        return true;
    }
    if (v == "no" || v == "false" || v == "off") {
        return false;
    }
    throw InputError("[" + s.name + "] " + e->key + " must be yes or no, not " + e->value, e->line);
}

std::vector<std::string> Ini::unused() const {
    std::vector<std::string> out;
    for (const auto& s : sections_) {
        for (const auto& e : s.entries) {
            if (!e.used) {
                out.push_back("line " + std::to_string(e.line) + ": [" + s.name + "] " + e.key);
            }
        }
    }
    return out;
}

}  // namespace ow
