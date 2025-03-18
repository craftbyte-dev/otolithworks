# Line and branch coverage with GCC or Clang's gcov format, read afterwards with gcovr.
option(OTOLITHWORKS_ENABLE_COVERAGE "Build with coverage instrumentation" OFF)

function(otolithworks_coverage target)
  if(OTOLITHWORKS_ENABLE_COVERAGE)
    if(MSVC)
      message(FATAL_ERROR "coverage builds need GCC or Clang")
    endif()
    target_compile_options(${target} PRIVATE --coverage -O0)
    # Public, so whatever links an instrumented library also links the gcov runtime.
    target_link_options(${target} PUBLIC --coverage)
  endif()
endfunction()
