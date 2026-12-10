// In general, we have a config file for things that might vary how we
// compile. In this case we don't have anything, but put a dummy in
// place so we don't need special handling for "no config file"
// framework always builds with Boost.Serialization (since 2.0 there is no
// build without it, and framework's code no longer tests this); defined
// for code outside framework that still does.
#define FP_HAVE_BOOST_SERIALIZATION 1

// The shared swig_rules files (serialize_shared_ptr.h,
// serialize_function.cc) keep a guard for projects that build without
// Boost.Serialization. framework always has it, so define it here
// rather than only on the library's compile line: every translation
// unit that includes those headers (the tests, the SWIG wrappers, code
// outside framework) then sees the same definitions.
#ifndef SWIG_HAVE_BOOST_SERIALIZATION
#define SWIG_HAVE_BOOST_SERIALIZATION 1
#endif
