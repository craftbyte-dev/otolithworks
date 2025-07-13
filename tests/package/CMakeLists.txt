# A project that uses an installed otolithworks, as CI builds it to check the package works.
cmake_minimum_required(VERSION 3.25)
project(otolithworks_consumer LANGUAGES CXX)

find_package(otolithworks REQUIRED)

add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE otolithworks::otolithworks_core)
