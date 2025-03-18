# Address and undefined behaviour sanitizers for GCC and Clang. Any finding stops the program,
# so a test that reads freed memory or overflows fails instead of passing by luck.
option(OTOLITHWORKS_SANITIZE "Build with the address and undefined behaviour sanitizers" OFF)

function(otolithworks_sanitize target)
  if(OTOLITHWORKS_SANITIZE)
    if(MSVC)
      message(FATAL_ERROR "the sanitizer build needs GCC or Clang")
    endif()
    target_compile_options(${target} PRIVATE
      -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
    target_link_options(${target} PUBLIC -fsanitize=address,undefined)
  endif()
endfunction()
