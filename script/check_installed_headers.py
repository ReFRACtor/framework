#!/usr/bin/env python3
"""Check that the code of every installed header is in the installed library.

A header whose .cc file isn't compiled into librefractor.so compiles in the code
of somebody who uses it and fails when that code is linked. For each header in
the build's install_manifest.txt, the .cc file of the same name beside it in the
source tree has to be one of the library's objects in build.ninja.

    check_installed_headers.py BUILD_DIR

Exits 1 if a header has no code, 0 otherwise. Used by script/check_all.sh.
"""

import argparse
import re
import sys
from pathlib import Path


def missing(build: Path, lib: Path) -> list[str]:
    manifest = (build / "install_manifest.txt").read_text().splitlines()
    installed = {Path(f).name for f in manifest if re.search(r"/include/refractor/[^/]+\.h$", f)}
    objects = re.compile(r"CMakeFiles/refractor\.dir/(\S+?\.cc)\.o")
    built = set(objects.findall((build / "build.ninja").read_text()))
    if not installed or not built:
        sys.exit(f"{build}: found {len(installed)} installed headers and {len(built)} library objects")
    return [
        str(h.relative_to(lib.parent))
        for h in sorted(lib.glob("*/*.h"))
        if h.name in installed and h.with_suffix(".cc").exists()
        and str(h.with_suffix(".cc").relative_to(lib)) not in built
    ]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("build", type=Path, help="a build directory, after ninja install")
    args = ap.parse_args()
    bad = missing(args.build, Path(__file__).resolve().parent.parent / "lib")
    if bad:
        print("These headers are installed, but their code isn't in the library (build it, or leave the")
        print("header out of the install in lib/CMakeLists.txt):")
        print("\n".join(bad))
        return 1
    print("check_installed_headers: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
