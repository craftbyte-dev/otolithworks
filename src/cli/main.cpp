#include <iostream>
#include <string>
#include <vector>

#include "otolithworks/cli.hpp"

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

int main(int argc, char** argv) {
#ifdef _WIN32
    // Write newlines as they are, so files written on Windows match those written elsewhere.
    _setmode(_fileno(stdout), _O_BINARY);
    _setmode(_fileno(stdin), _O_BINARY);
#endif
    std::vector<std::string> words(argv + 1, argv + argc);
    return ow::cli::run(words, std::cin, std::cout, std::cerr);
}
