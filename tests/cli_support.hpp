#pragma once

// What the command line tests share: a way to run the program in memory and to write the
// files its commands read.

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "otolithworks/cli.hpp"

namespace cli_test {

struct Result {
    int status;
    std::string out;
    std::string err;
};

/// Runs the program on the words given, with `input` on standard input.
inline Result run(std::vector<std::string> words, const std::string& input = "") {
    std::istringstream in(input);
    std::ostringstream out;
    std::ostringstream err;
    int status = ow::cli::run(words, in, out, err);
    return {status, out.str(), err.str()};
}

/// Writes a file into the temporary directory under a name unique to the test that asks.
inline std::string scratch(const std::string& name, const std::string& content) {
    auto path = std::filesystem::temp_directory_path() / ("otolithworks-cli-" + name);
    std::ofstream(path, std::ios::binary) << content;
    return path.string();
}

/// A whiting stock of ages 1 to 10+ with growth, weight, ogives and M.
inline const char* const whiting_stock =
    "[stock]\nname = North Shoal whiting\nfirst age = 1\nlast age = 10\nfbar from = 2\n"
    "fbar to = 5\n"
    "[growth]\nlinf = 45\nk = 0.3\nt0 = -0.3\n"
    "[length weight]\na = 0.006\nb = 3.1\n"
    "[maturity]\nl50 = 22\nl95 = 27\n"
    "[selectivity]\nl50 = 25\nl95 = 30\n"
    "[mortality]\nm = 0.2\n";

}  // namespace cli_test
