# ReFRACtor framework 2.0: release notes

2.0 is under development on `develop_2_0` (`claude_notes/modernization_plan.md`). Each change a user of the
library may notice is listed here as it is made; the "Porting refractor-muses" section (plan §9) is filled in
from the plan's table when the bindings change.

## Build

* C++23 is required (C++14 before), and Boost's `regex` library is no longer used.

## API changes

* `IfstreamCs(Fname, Comment_start)`: `Comment_start` is plain text, no longer a regular expression. Each line is
  cut at the first occurrence of it. A comment start that was meant as a pattern (none is known: framework passes
  only the default `"#"`) must be replaced by the literal text.

## Porting refractor-muses

Nothing yet.
