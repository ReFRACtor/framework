#!/usr/bin/env python3
# F0 step 9a, bug 189 (ruling (e), 2026-12-11): decode binary golden
# archives (lib/Implementation/golden_archive.h, normalized .bin.gz) to XML
# with whatever refractor.framework is on the path, so the golden files of
# two builds can be compared as XML. Used with the build before the change
# for the committed files (which keeps their null observer entries when
# read; the build after the change drops them) and the build after it for
# the regenerated ones.
#
#   golden_xml_decode.py <output dir> <file.bin.gz> ...
#
# Each file is written as <output dir>/<parent>_<name>.xml, normalized back
# (the test data and ABSCO directories as their tokens). srcdir and
# abscodir are read as test_all reads them.
import gzip
import os
import struct
import sys

import refractor.framework as rf

data_token = b"@REFRACTOR_TEST_DATA@/"
absco_token = b"@REFRACTOR_ABSCO_DIR@"
srcdir = os.environ.get("srcdir", "/data2/smythdata/refractor-framework")
data_dir = (srcdir + "/test/unit/data/").encode()
absco_dir = os.environ.get("abscodir", srcdir + "/test/unit/data/in/absco").encode()


def replace_prefix(a, old, new):
    # A binary archive string is its length (8 bytes) then its characters;
    # replace only strings that start with old, fixing the length.
    out = bytearray()
    i = 0
    while True:
        j = a.find(old, i)
        if j < 0:
            out += a[i:]
            return bytes(out)
        if j >= 8:
            (n,) = struct.unpack("<Q", a[j - 8:j])
            if n >= len(old) and j + n <= len(a):
                out += a[i:j - 8] + struct.pack("<Q", n - len(old) + len(new)) + new
                i = j + len(old)
                continue
        out += a[i:j + len(old)]
        i = j + len(old)


def main():
    outdir = sys.argv[1]
    os.makedirs(outdir, exist_ok=True)
    for f in sys.argv[2:]:
        with gzip.open(f) as fh:
            d = fh.read()
        d = replace_prefix(replace_prefix(d, data_token, data_dir), absco_token, absco_dir)
        obj = rf.serialize_read_binary(d)
        x = rf.serialize_write_string(obj)
        if isinstance(x, bytes):
            x = x.decode()
        x = x.replace(absco_dir.decode(), absco_token.decode()).replace(
            data_dir.decode(), data_token.decode())
        name = os.path.basename(os.path.dirname(f)) + "_" + os.path.basename(f)[:-len(".bin.gz")]
        with open(os.path.join(outdir, name + ".xml"), "w") as fh:
            fh.write(x)
        print("wrote", name)


if __name__ == "__main__":
    main()
