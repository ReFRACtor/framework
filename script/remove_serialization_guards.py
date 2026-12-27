#!/usr/bin/env python3
"""F0 step 7 (claude_notes/modernization_plan.md): remove framework's
"#ifdef FP_HAVE_BOOST_SERIALIZATION" guards, keeping the guarded code and
dropping an "#else" branch (framework always builds with serialization;
refractor_config.h still defines the macro for code outside framework).

    remove_serialization_guards.py FILE ...

Prints each file changed and the number of guards removed."""
import re
import sys

GUARD = re.compile(r"^\s*#\s*ifdef\s+FP_HAVE_BOOST_SERIALIZATION\b")
IF = re.compile(r"^\s*#\s*if")
ELSE = re.compile(r"^\s*#\s*(else|elif)\b")
ENDIF = re.compile(r"^\s*#\s*endif\b")


def strip(lines):
    out = []
    # A stack of the open #if blocks: None for an ordinary one, else
    # "keep" or "drop" for a guard (its #if branch kept, its #else dropped)
    stack = []
    n = 0
    for line in lines:
        dropping = any(s == "drop" for s in stack)
        if GUARD.match(line):
            stack.append("keep")
            n += 1
            continue
        if IF.match(line):
            stack.append(None)
        elif ELSE.match(line) and stack and stack[-1] is not None:
            if not line.lstrip().startswith("#else"):
                raise RuntimeError("#elif in a serialization guard: " + line)
            stack[-1] = "drop"
            continue
        elif ENDIF.match(line):
            if not stack:
                raise RuntimeError("unbalanced #endif")
            if stack.pop() is not None:
                continue
        if not dropping:
            out.append(line)
    if stack:
        raise RuntimeError("unbalanced #if")
    return out, n


def main(files):
    for f in files:
        with open(f) as fh:
            lines = fh.readlines()
        out, n = strip(lines)
        if n:
            with open(f, "w") as fh:
                fh.writelines(out)
            print(f"{f}: {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
