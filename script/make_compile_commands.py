#!/usr/bin/env python3
"""Write a compile_commands.json that clangd can use, from the one CMake writes.

Run from a build directory, inside the pixi environment:

    python <srcdir>/script/make_compile_commands.py

CMake writes compile_commands.json there (CMAKE_EXPORT_COMPILE_COMMANDS is set
in the top CMakeLists.txt). It has the conda gcc's command lines, which clang
can't use as they are. This writes clangd/compile_commands.json in the build
directory with the same changes geocal's script of the same name makes: gcc-only
options removed, the conda gcc install and sysroot added, and a shim for
blitz's missing llvm config (clangd/shim/). It then links the file into the
source tree, where clangd looks for it (the link is in .gitignore).

Rerun this after a change to the list of source files or the build flags.
"""
import glob
import json
import os
import re
import shlex
import sys

# gcc-only options that clang rejects with "unknown argument" (conda's debug
# flags have -fvar-tracking-assignments). Add more here if they show up.
GCC_ONLY = re.compile(r"^-f(no-)?var-tracking.*$")

prefix = os.environ.get("CONDA_PREFIX")
if not prefix:
    sys.exit("run inside the pixi environment")
if not os.path.exists("compile_commands.json"):
    sys.exit("no compile_commands.json here: run from a configured build "
             "directory")
gccdir = sorted(glob.glob(f"{prefix}/lib/gcc/x86_64-conda-linux-gnu/*"))[-1]
outdir = os.path.abspath("clangd")
shim = f"{outdir}/shim"
os.makedirs(f"{shim}/blitz/llvm", exist_ok=True)
with open(f"{shim}/blitz/llvm/bzconfig.h", "w") as fh:
    fh.write("#include <blitz/gnu/bzconfig.h>\n")
extra = [
    f"--gcc-install-dir={gccdir}",
    f"--sysroot={prefix}/x86_64-conda-linux-gnu/sysroot",
    f"-isystem{shim}",
]

with open("compile_commands.json") as fh:
    entries_in = json.load(fh)
entries = []
srcdir = None
for e in entries_in:
    # Only C and C++, the Fortran files are no use to clang.
    if not re.search(r"\.(cc|cpp|cxx|c)$", e["file"]):
        continue
    args = e.get("arguments") or shlex.split(e["command"])
    args = [a for a in args if not GCC_ONLY.match(a)]
    entries.append({"directory": e["directory"], "file": e["file"],
                    "arguments": args[:1] + extra + args[1:]})
    m = re.match(r"(.*)/lib/Support/", e["file"])
    if m:
        srcdir = m.group(1)
with open(f"{outdir}/compile_commands.json", "w") as fh:
    json.dump(entries, fh, indent=1)
print(f"wrote {len(entries)} entries to {outdir}/compile_commands.json")
if srcdir:
    link = f"{srcdir}/compile_commands.json"
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(f"{outdir}/compile_commands.json", link)
    print(f"linked as {link}")
