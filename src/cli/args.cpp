#include "args.hpp"

#include "otolithworks/text.hpp"

namespace ow::cli {

std::optional<std::string> Args::option(std::string_view name) {
    std::string key = "--" + std::string(name);
    for (std::size_t i = 0; i < words_.size(); ++i) {
        const std::string& w = words_[i];
        if (w == key) {
            if (i + 1 >= words_.size()) {
                throw UsageError(key + " needs a value");
            }
            std::string value = words_[i + 1];
            words_.erase(words_.begin() + static_cast<std::ptrdiff_t>(i),
                         words_.begin() + static_cast<std::ptrdiff_t>(i) + 2);
            return value;
        }
        if (w.size() > key.size() && w.compare(0, key.size(), key) == 0 && w[key.size()] == '=') {
            std::string value = w.substr(key.size() + 1);
            words_.erase(words_.begin() + static_cast<std::ptrdiff_t>(i));
            if (value.empty()) {
                throw UsageError(key + " needs a value");
            }
            return value;
        }
    }
    return std::nullopt;
}

std::optional<double> Args::number(std::string_view name) {
    auto value = option(name);
    if (!value) {
        return std::nullopt;
    }
    auto v = text::number(*value);
    if (!v) {
        throw UsageError("--" + std::string(name) + " takes a number, not '" + *value + "'");
    }
    return v;
}

bool Args::flag(std::string_view name) {
    std::string key = "--" + std::string(name);
    for (std::size_t i = 0; i < words_.size(); ++i) {
        if (words_[i] == key) {
            words_.erase(words_.begin() + static_cast<std::ptrdiff_t>(i));
            return true;
        }
    }
    return false;
}

std::vector<std::string> Args::finish(std::size_t least, std::size_t most) {
    for (const auto& w : words_) {
        // A lone "-" names standard input and a negative number is a value, not an option.
        if (w.size() > 1 && w[0] == '-' && !text::number(w)) {
            throw UsageError("unknown option " + w);
        }
    }
    if (words_.size() < least) {
        throw UsageError(least == 1 && most == 1 ? "expected a file" : "too few arguments");
    }
    if (words_.size() > most) {
        throw UsageError("too many arguments");
    }
    return words_;
}

}  // namespace ow::cli
