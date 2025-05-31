#pragma once

#include <string_view>

namespace ow::cli {

/// The files the commands read, as `otolithworks help files` prints them.
std::string_view file_formats();

}  // namespace ow::cli
