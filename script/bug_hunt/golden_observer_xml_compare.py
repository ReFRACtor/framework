#!/usr/bin/env python3
# F0 step 9a, bug 189 (ruling (e), 2026-12-11): check that a golden archive
# regenerated after the change differs from the committed one only by the
# observer entries no longer written. Takes the XML of the two (written by
# golden_xml_decode.py: the committed file decoded by the build before the
# change, the new one by the build after it).
#
#   golden_observer_xml_compare.py <old xml dir> <new xml dir>
#
# For each file in both: from the old XML remove every item of an olist or
# colist whose weak_ptr is null (px class_id="-1") and fix the list's
# count; drop the attributes that only number classes (class_id,
# class_id_reference, tracking_level, version), which move when the first
# item of a type is removed; then the two trees must be equal. Prints per
# file the number of null entries removed and whether the rest is equal.
import os
import sys
import xml.etree.ElementTree as ET

numbering = ("class_id", "class_id_reference", "tracking_level", "version")


def is_null_entry(item):
    w = item.find("weak_ptr")
    if w is None:
        return False
    px = w.find("px")
    return px is not None and px.get("class_id") == "-1" and len(px) == 0


def drop_null_entries(root):
    n = 0
    for lst in root.iter():
        if lst.tag not in ("olist", "colist"):
            continue
        items = [c for c in lst if c.tag == "item"]
        nulls = [c for c in items if is_null_entry(c)]
        for c in nulls:
            lst.remove(c)
        if nulls:
            cnt = lst.find("count")
            cnt.text = str(int(cnt.text) - len(nulls))
        n += len(nulls)
    return n


def strip(root):
    for e in root.iter():
        for a in numbering:
            e.attrib.pop(a, None)
        # item_version is written with a list's first item's class
        if e.tag == "item_version":
            e.text = ""


def count_null_entries(root):
    return sum(1 for lst in root.iter() if lst.tag in ("olist", "colist")
               for c in lst if c.tag == "item" and is_null_entry(c))


def first_difference(a, b, path=""):
    if a.tag != b.tag or a.attrib != b.attrib or (a.text or "").strip() != (b.text or "").strip():
        return f"{path}/{a.tag}: {a.tag} {a.attrib} {(a.text or '').strip()[:60]!r} | " \
               f"{b.tag} {b.attrib} {(b.text or '').strip()[:60]!r}"
    if len(a) != len(b):
        return f"{path}/{a.tag}: {len(a)} children | {len(b)}"
    for x, y in zip(a, b):
        d = first_difference(x, y, path + "/" + a.tag)
        if d:
            return d
    return None


def main():
    old_dir, new_dir = sys.argv[1], sys.argv[2]
    bad = 0
    total = 0
    for name in sorted(os.listdir(new_dir)):
        n_new_null = count_null_entries(ET.parse(os.path.join(new_dir, name)).getroot())
        if not os.path.exists(os.path.join(old_dir, name)):
            print(f"{name}: new file, null entries {n_new_null}")
            bad += n_new_null != 0
            continue
        old = ET.parse(os.path.join(old_dir, name)).getroot()
        new = ET.parse(os.path.join(new_dir, name)).getroot()
        n = drop_null_entries(old)
        total += n
        strip(old)
        strip(new)
        d = first_difference(old, new)
        print(f"{name}: null entries removed {n}, in the new {n_new_null}, rest "
              + ("equal" if d is None else "DIFFERS: " + d))
        bad += (d is not None) or n_new_null != 0
    print(f"{total} null entries removed in all; {bad} files with other differences")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
