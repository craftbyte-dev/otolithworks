#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "cli_support.hpp"
#include "otolithworks/text.hpp"

using cli_test::run;

namespace {

/// The command lines in the README's sh blocks, with their example paths made absolute.
std::vector<std::vector<std::string>> readme_commands() {
    std::string root = std::string(OTOLITHWORKS_EXAMPLES);
    std::ifstream in(root + "/../README.md");
    REQUIRE(in);
    std::vector<std::vector<std::string>> out;
    bool in_block = false;
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("```", 0) == 0) {
            in_block = line == "```sh";
            continue;
        }
        if (!in_block || line.rfind("otolithworks ", 0) != 0) {
            continue;
        }
        std::vector<std::string> words;
        for (auto w : ow::text::fields(line)) {
            std::string word(w);
            if (word.rfind("examples/", 0) == 0) {
                word = root + word.substr(std::string("examples").size());
            }
            words.push_back(word);
        }
        words.erase(words.begin());
        out.push_back(words);
    }
    return out;
}

}  // namespace

TEST_CASE("every command line in the README runs", "[readme]") {
    auto commands = readme_commands();
    REQUIRE(commands.size() >= 20);
    for (const auto& words : commands) {
        INFO("otolithworks " << words.front());
        auto r = run(words);
        CHECK(r.status == 0);
        CHECK(r.err.empty());
        CHECK_FALSE(r.out.empty());
    }
}

TEST_CASE("the README names every command the program has", "[readme]") {
    auto help = run({"help"});
    std::ifstream in(std::string(OTOLITHWORKS_EXAMPLES) + "/../README.md");
    std::stringstream readme;
    readme << in.rdbuf();
    std::istringstream lines(help.out);
    std::string line;
    bool listing = false;
    int checked = 0;
    while (std::getline(lines, line)) {
        if (line == "commands:") {
            listing = true;
            continue;
        }
        if (!listing || line.empty()) {
            if (listing) {
                break;
            }
            continue;
        }
        auto name = std::string(ow::text::fields(line).front());
        // simulate is described among the management tools rather than shown as a line.
        if (name == "simulate") {
            continue;
        }
        INFO(name);
        CHECK(readme.str().find("otolithworks " + name + " ") != std::string::npos);
        ++checked;
    }
    CHECK(checked >= 20);
}
