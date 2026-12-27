#!/usr/bin/env python3
"""Write a summary of an HDF5 (or netCDF 4) file, one line for each group,
dataset and attribute, so that git can show what changed in it:

  hdf5_summary.py FILE

"make -C env git-hdf5-diff" makes it git's textconv driver for the files kept
in LFS (.gitattributes: diff=lfs). Files that aren't HDF5 are passed through,
or named with their size and checksum if they are binary.
"""

import hashlib
import sys

import h5py
import numpy as np


def digest(data):
    return hashlib.sha256(data).hexdigest()[:16]


def summary(value):
    """Shape, type, range and checksum of an array."""
    value = np.asarray(value)
    line = f"{value.shape} {value.dtype}"
    if value.size == 0:
        return line
    if value.size == 1:
        return f"{line} {value.reshape(-1)[0]!r}"
    if value.dtype.kind in "iuf":
        finite = value[np.isfinite(value)]
        if finite.size:
            line += f" min {finite.min():.10g} max {finite.max():.10g} mean {finite.mean(dtype=float):.10g}"
        if finite.size != value.size:
            line += f" not finite {value.size - finite.size}"
    data = repr(value.tolist()).encode() if value.dtype.hasobject else value.tobytes()
    return f"{line} sha256 {digest(data)}"


def write_attributes(name, obj):
    for key in sorted(obj.attrs):
        # A netCDF dimension scale lists references, which differ in each file
        if key in ("DIMENSION_LIST", "REFERENCE_LIST"):
            continue
        try:
            print(f"{name}@{key} {summary(obj.attrs[key])}")
        except (OSError, TypeError) as e:
            print(f"{name}@{key} not read: {e}")


def write_group(name, group):
    write_attributes(name or "/", group)
    for key in sorted(group):
        path = f"{name}/{key}"
        link = group.get(key, getlink=True)
        if not isinstance(link, h5py.HardLink):
            print(f"{path} -> {getattr(link, 'filename', '')}:{link.path}")
            continue
        obj = group[key]
        if isinstance(obj, h5py.Group):
            print(f"{path}/")
            write_group(path, obj)
        elif isinstance(obj, h5py.Dataset):
            try:
                print(f"{path} {summary(obj[()])}")
            except (OSError, TypeError) as e:
                print(f"{path} not read: {e}")
            write_attributes(path, obj)
        else:
            print(f"{path} {type(obj).__name__}")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    fname = sys.argv[1]
    if h5py.is_hdf5(fname):
        with h5py.File(fname, "r") as f:
            write_group("", f)
        return
    with open(fname, "rb") as fh:
        data = fh.read()
    if b"\0" in data[:8000]:
        print(f"binary, {len(data)} bytes, sha256 {digest(data)}")
    else:
        sys.stdout.buffer.write(data)


if __name__ == "__main__":
    main()
