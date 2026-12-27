#ifndef REFRACTOR_CONFIG_H
#define REFRACTOR_CONFIG_H
// framework's configuration, included by the installed headers (through
// generic_object.h), so code built against framework sees the same
// definitions as the library. It has only macros that name this project
// or the shared rules library; what only framework's own build needs
// (HAVE_FEENABLEEXCEPT, FP_HAVE_STD_STACKTRACE) stays on its compile lines.
// swig_rules/create_python_init.py needs the name <module>_config.h.

// framework always builds with Boost.Serialization, and its own code doesn't
// test this; it is for code outside framework that does.
#define FP_HAVE_BOOST_SERIALIZATION 1

// Namespace of GenericObject and of the code shared with other projects, and
// that it has Boost.Serialization: the names swig_rules/ uses, and those of
// the rules library that replaces it.
#define SWIG_MAPPER_NAMESPACE FullPhysics
#define SWIG_HAVE_BOOST_SERIALIZATION 1
#define CXX_PYTHON_RULES_NAMESPACE FullPhysics
#define CXX_PYTHON_RULES_HAVE_BOOST_SERIALIZATION 1
#endif
