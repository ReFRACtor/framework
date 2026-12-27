# A project that uses the installed framework library, as code outside this
# repository would: find_package(Refractor), link refractor::refractor. Built
# and run by run.sh. It gets nothing but Refractor_DIR, so what it needs has to
# come from the package.
cmake_minimum_required(VERSION 3.27)
project(refractor_sdk_consumer LANGUAGES CXX)

# Strict standard C++: Blitz then needs the package's -pthread
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Refractor REQUIRED)

add_executable(consumer main.cc)
target_link_libraries(consumer PRIVATE refractor::refractor)

# Every installed header, each compiled in one file with the others: all of
# them have to be there, and need nothing the package doesn't give. A name
# without "refractor/" must not be found.
get_target_property(_includes refractor::refractor INTERFACE_INCLUDE_DIRECTORIES)
set(_all "")
foreach(dir IN LISTS _includes)
  file(GLOB _headers RELATIVE ${dir} ${dir}/refractor/*.h)
  foreach(h IN LISTS _headers)
    string(APPEND _all "#include \"${h}\"\n")
  endforeach()
  if(EXISTS ${dir}/generic_object.h)
    message(FATAL_ERROR "${dir} is exported: the headers are found without refractor/")
  endif()
endforeach()
if(NOT _all)
  message(FATAL_ERROR "No refractor/*.h in the exported include directories: ${_includes}")
endif()
file(CONFIGURE OUTPUT all_headers.cc CONTENT "${_all}
#ifdef Py_PYTHON_H
#error \"an installed header includes Python.h\"
#endif
" @ONLY)
target_sources(consumer PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/all_headers.cc)
