# `Exception::operator<<` and gcc's `-fsanitize=vptr` (2026-11-13)

Found in geocal on 2026-11-13; written here so framework does the same. **Not done in framework yet** (the
maintainer asked for this note only, no code change yet).

## The problem

`fp_exception.h` has `operator<<` as a member template:

    template<class T> inline Exception& operator<<(const T& V)

With gcc 15's `-fsanitize=vptr` (part of `-fsanitize=undefined`, so the `REFRACTOR_SANITIZERS` build), a
chain `e << a << b << c ...` takes compile time that doubles with each `<<`. `vptr` checks the object of
every member function call on a polymorphic class; in a chain that object is the whole chain to its left.
It is a gcc bug, not a problem in the code.

geocal's numbers (gcc 15.2, `-Og -g`, blitz headers in scope), for one chain in a member function:

| `<<` in the chain | compile time with `vptr` |
|---|---|
| 17 | 8 s |
| 20 | 25 s |
| 23 | more than 4 minutes |
| 22 (the real files) | more than 11 hours, never finished |

With only the exception header included, 26 `<<` still compiled in 3 s, so how bad it gets depends on what
else is in scope. Every other UBSan check, and ASan, compiled the same files in seconds. `std::ostream`
chains are not affected.

framework has chains this long on an `Exception` (counted 2026-11-13, 15 or more `<<`):
`lib/Implementation/absco_hdf.cc` (20), `lib/Implementation/absco_aer.cc` (20),
`lib/Support/auto_derivative.h` (18, a header many files include), `lib/Implementation/ils_grating.cc`
(two of 16).

## The fix (what geocal did)

Rename the member to `append` and add a free function that calls it, with a comment saying why:

    template<class T> Exception& append(const T& V) { ... the old operator<< body ... }
    ...
    template<class T> inline Exception& operator<<(Exception& E, const T& V)
    {
      return E.append(V);
    }

`e << x` is unchanged for callers. Derived exception classes still work (a derived lvalue binds to
`Exception&`). The one thing it drops is `<<` on a temporary (`Exception() << x`), which neither geocal nor
framework uses (`git grep` for `Exception(...) <<` in `lib/` found none, 2026-11-13). With the free function, geocal's 23-`<<` test chain compiles in 4 s and the two
real files in 5 s each, with `vptr` on. Splitting each long chain into two statements also works, but has
to be repeated for every new long chain.

geocal: `lib/GeoCalCore/Support/geocal_exception.h` (the comment above the free `operator<<`) and the test
`geocal_exception/long_chain`. Details in geocal's `claude_notes/modernization_progress_log.md`, entry
"2026-11-13: ... `Exception` `operator<<` made a free function".

## When

The maintainer's decision (2026-11-13): the change is small, so make it rather than wait for a hang. The
first sanitizer build is at FT0 (`REFRACTOR_SANITIZERS`), before F1 step 6 rewrites `Exception`, so change
`fp_exception.h` before that run. F1 step 6 then copies the skeleton's `skeleton_exception.h`, which should
have the free function by then (the same note is in the skeleton's `claude_notes/`); if it doesn't, keep
the free function in the port.
