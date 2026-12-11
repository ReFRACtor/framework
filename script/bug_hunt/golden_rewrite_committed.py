#!/usr/bin/env python3
# F0 step 9a, bug 189 (ruling (e), 2026-12-11): rewrite committed golden
# archives with the installed build (read, write again, normalized,
# gzipped), so the new file keeps the committed values and loses only what
# the build no longer writes. Used for OpticalPropertiesWrtRt and
# OpticalPropertiesWrtInput, whose fresh write also changes an
# uninitialized member (bug 218), so the generator's files would have
# differed by more than the dropped observer entries.
#
#   golden_rewrite_committed.py <in.bin.gz> <out.bin.gz> [<in> <out> ...]
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refractor.framework as rf
from golden_xml_decode import (
    absco_dir,
    absco_token,
    data_dir,
    data_token,
    replace_prefix,
)

for src, dst in zip(sys.argv[1::2], sys.argv[2::2]):
    with gzip.open(src) as fh:
        d = fh.read()
    d = replace_prefix(replace_prefix(d, data_token, data_dir), absco_token, absco_dir)
    a = rf.serialize_write_binary(rf.serialize_read_binary(d))
    a = replace_prefix(replace_prefix(a, absco_dir, absco_token), data_dir, data_token)
    with gzip.GzipFile(dst, "wb", mtime=0) as f:
        f.write(a)
    print("rewrote", src, "->", dst, len(d), len(a))
