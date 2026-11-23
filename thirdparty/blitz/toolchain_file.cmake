# Force C++11 or else build will fail if C++17+ is detected due to not
# being able to find timespec_get
set(CMAKE_CXX_STANDARD 11)

# Blitz is built thread safe (BZ_THREADSAFE, see blitz.cmake), and blitz.h
# refuses to compile without compiler thread support. CMake appends this to
# the flags from the environment (e.g. conda's CXXFLAGS)
set(CMAKE_CXX_FLAGS_INIT "-pthread")
