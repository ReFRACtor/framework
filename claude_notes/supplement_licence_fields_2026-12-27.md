# Licence fields of the RT recipes in refractor-build-supplement (2026-12-27)

For the refractor-muses session, which keeps the supplement; written by the framework 2.0 session at the maintainer's
request. The supplement was only read (at `5e0ef4d`). Nothing in framework waits on this.

`lidort`, `vlidort` and `lidort-twostream` in `muses-package/` all say `license: GPL-3.0-only`. GPL 3 is right, but:

1. **`lidort` and `vlidort`**: the notices in the sources (checked at `v1.12.0`, which the recipes build) say "either
   version 3.0 of the License, or any later version", and both libraries contain LAPACK routines under a modified BSD
   licence: `GPL-3.0-or-later AND BSD-3-Clause`.
2. **`lidort-twostream`**: `GPL-3.0-only` can stay (`thirdparty/README.md`, "Licences of the RT codes").
3. **No `license_file` in any of the three**, so the recipes ask for no licence text in the packages.
   - `lidort`, `vlidort`: the texts are in the checkout at `v1.12.0`, `thirdparty/vlidort-2.8/docs/`:
     `GNU_General_3p0.txt`, `VLIDORT_2.8.3_License_statement.txt`, `FO_1.5.3_License_statement.txt`,
     `LAPACK_Modified_BSD_License.txt`. LIDORT's own statement is a file only on `develop_2_0`
     (`thirdparty/lidort-3.8/docs/`, not pushed yet); at `v1.12.0` it is in the source files.
   - `lidort-twostream` builds from `86cbfaac`, which has no licence text in `thirdparty/`: a copy of the GPL text beside
     the recipe, or a newer revision (which also brings changed 2stream sources).

For `lidort` and `vlidort` this takes the recipe fields and a build number bump. `muses-vlidort`
(`LicenseRef-UNLICENSED`, with a note that VLIDORT is GPL 3 and the wrapper JPL's) is the maintainer's to judge.
