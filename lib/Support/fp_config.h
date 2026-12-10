// In general, we have a config file for things that might vary how we
// compile. In this case we don't have anything, but put a dummy in
// place so we don't need special handling for "no config file"
// framework always builds with Boost.Serialization (since 2.0 there is no
// build without it, and framework's code no longer tests this); defined
// for code outside framework that still does.
#define FP_HAVE_BOOST_SERIALIZATION 1
