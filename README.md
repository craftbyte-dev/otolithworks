# otolithworks

Fish stock assessment from the samples a fisheries laboratory actually holds:
otolith ages, length measurements, catch at age, commercial logbooks and
research surveys.

## Building

C++20 and CMake 3.25. The tests use Catch2, fetched at configure time.

```
cmake -S . -B build
cmake --build build
ctest --test-dir build
```
