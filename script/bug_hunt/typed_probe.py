"""The degenerate argument probe: every constructor, method, static function
and property setter of the wrapped classes, called with arguments of the
types its C++ signature names, one argument at a time made degenerate (0,
-1, a huge number, NaN, infinity, empty and odd shaped arrays, empty and
long strings, default constructed objects). From geocal's and
cxx-python-skeleton's kits, rewritten for SWIG.

Usage (run_probe.sh sets the environment):
    typed_probe.py [--small] [--list] [--jobs N] [--module NAME] OUT [class ...]

The signatures come from SWIG itself: an overloaded function lists its C++
prototypes when called with wrong arguments, another names the type of the
argument it refuses. Objects come from test_support/swig_smoke_table.py
(the factories and the serialized configuration fixtures), loaded once; each
method is then tried in a forked copy of the process, so a crash or a changed
object can't reach another method. A call that ends the process is recorded,
and the method goes on in a new copy after that call; each ending is tried
again alone in a copy of its own.

OUT gets calls.txt (every call and its result) and report.txt:
  CRASH    the process ended on a signal
  EXIT     the process ended itself (a Fortran STOP, exit())
  SLOW     over the time limit of a call
  RANGE    the exception came from a check that only a Debug build has
           (Blitz's): without it, in Release, that is a wrong memory access
--small leaves out the huge integers (for the sanitizers, where they only
give failed allocations). --none tries None for every object too, which is
known to crash (bug 33, until F5 step 5). --list prints the classes without an object.
"""

import collections
import concurrent.futures
import contextlib
import glob
import importlib
import itertools
import os
import re
import resource
import shutil
import signal
import sys
import tempfile
import threading
import time
import warnings

import numpy as np

args = sys.argv[1:]
# the forks are of a process whose other threads only wait
warnings.simplefilter("ignore", DeprecationWarning)


def option(name, value=False):
    if name not in args:
        return None
    i = args.index(name)
    args.pop(i)
    return args.pop(i) if value else True


SMALL = option("--small")
NONE = option("--none")
LIST = option("--list")
JOBS = int(option("--jobs", True) or 6)
MODULE = option("--module", True)
OUT = os.path.abspath(args.pop(0))
ALARM = int(os.environ.get("BH_ALARM", "20"))
GROW = int(os.environ.get("BH_GROW_GB", "3"))
os.makedirs(OUT, exist_ok=True)

if MODULE:
    rf = importlib.import_module(MODULE)
    classes = {n: c for n, c in vars(rf).items() if isinstance(c, type) and not n.startswith("_")}
    ctx = None
else:
    from refractor import framework as rf
    from test_support import swig_class_table, swig_smoke_table

    classes = {n: getattr(rf, n) for n in swig_class_table.swig_classes() if hasattr(rf, n)}
    ctx = swig_smoke_table.shared_ctx()
    protected = {(n, a) for n, e in swig_class_table.swig_classes().items() for a in e["protected"]}


class Bogus:
    """An argument no function takes"""


_made = {}


def make(name):
    """A new object of class name, or the fixtures' one; None if there is none."""
    try:
        return ctx.build(name) if ctx else classes[name]()
    except Exception:
        return None


def obj(name):
    if name not in _made:
        _made[name] = make(name)
    return _made[name]


def subclass_object(name):
    o = obj(name)
    if o is not None or name not in classes:
        return o
    c = classes[name]
    for n, k in sorted(classes.items()):
        if n != name and issubclass(k, c) and obj(n) is not None:
            return obj(n)
    return None


def default(name):
    try:
        return classes[name]()
    except Exception:
        return None


def split(body):
    depth, cur, parts = 0, "", []
    for ch in body:
        depth += (ch in "<(") - (ch in ">)")
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    return [p.strip() for p in [*parts, cur] if p.strip()]


def balanced(s, i):
    """The text between the parenthesis at s[i] and its partner."""
    depth = 0
    for j in range(i, len(s)):
        depth += (s[j] == "(") - (s[j] == ")")
        if depth == 0:
            return s[i + 1 : j]
    return ""


def signatures(f, nself):
    """[[type, ...], ...] of the function, self left out."""
    try:
        f(*[Bogus()] * 40)
    except TypeError as e:
        msg = str(e)
    except Exception:
        return []
    else:
        return []
    sigs = []
    for ln in msg.splitlines():
        ln = ln.strip()
        if ln.count("(") and "::" in ln and not ln.startswith("Wrong"):
            sigs.append(split(balanced(ln, ln.index("("))))
    if sigs:
        return [list(t) for t in dict.fromkeys(map(tuple, sigs))]
    m = re.search(r"(?:expected|takes) (?:at most |exactly )?(\d+)", msg)
    n = int(m.group(1)) - nself if m else None
    m = re.search(r"takes (\d+) positional|from (\d+) to (\d+) positional", msg)
    if m:  # a python method: the count has self in it
        n = int(m.group(3) or m.group(1)) - nself
    if n is None or n < 0 or n > 20:
        return []
    return [discover(f, n)] if n else [[]]


def discover(f, n):
    """The types of the n arguments, from the errors that name them."""
    types = [None] * n
    a = [Bogus()] * n
    for _ in range(n + 1):
        try:
            f(*a)
            break
        except TypeError as e:
            m = re.search(r"argument (\d+) of type '(.*)'", str(e).replace("\n", " "))
            if not m:
                break
            # numbered with self, which a static function doesn't have: the
            # first bogus argument is the one meant
            i = next((k for k in range(n) if isinstance(a[k], Bogus)), None)
            if i is None:
                break
            types[i] = m.group(2)
            v = values(types[i])[0]
            if not v:
                break
            a[i] = v[0]
        except Exception:
            break
    return [t or "?" for t in types]


INTS = "int|unsigned int|long|unsigned long|size_t|std::size_t|short|unsigned short|uint|long long|unsigned long long"
FORK = threading.Lock()
DEFAULTS = set()
noarg = collections.Counter()  # types there is no value for


def templates():
    """{C++ type: (ordinary, degenerate)} of the value templates, whose
    default constructed objects are empty."""
    res = {}
    for r in range(1, 5):
        sh = (3,) * r if r < 4 else (2,) * r
        v, j = np.arange(1.0, 1 + np.prod(sh)).reshape(sh), np.ones((*sh, 2))
        with contextlib.suppress(AttributeError):
            ad = getattr(rf, f"ArrayAd_double_{r}")
            a, d = ad(v, j), [ad(v), ad(np.zeros((0,) * r), np.zeros((0,) * r + (2,))), ad(np.full(sh, np.nan), j),
                              ad(np.ones((5,) * r), np.ones((5,) * r + (7,)))]
            res[f"ArrayAd< double,{r} >"] = [a], d
            u = getattr(rf, f"ArrayAdWithUnit_double_{r}")
            res[f"ArrayAdWithUnit< double,{r} >"] = [u(a, "m"), u(a, "nm")], [u(), *(u(x, "nm") for x in d)]
            u = getattr(rf, f"ArrayWithUnit_double_{r}")
            res[f"ArrayWithUnit< double,{r} >"] = (
                [u(v, "m"), u(v, "nm"), u(v, "cm^-1"), u(v, "deg")],
                [u(), u(np.zeros((0,) * r), "nm"), u(v, "K"), u(np.ones((5,) * r), "nm"), u(-v, "nm")])
    with contextlib.suppress(AttributeError):
        A = next(getattr(rf, n) for n in ("AutoDerivativeDouble", "AutoDerivative_double") if hasattr(rf, n))
        res["AutoDerivative< double >"] = [A(1.5, np.ones(2))], [A(1.5), A(0.0, np.ones(2)), A(1.0, np.ones(7)), A(float("nan"))]
    for x in itertools.chain.from_iterable(d for _, d in res.values()):
        DEFAULTS.add(id(x))
    return res


TEMPLATES = None


def values(t):
    """(ordinary alternatives, degenerate values) of a parameter of C++ type t."""
    t = re.sub(r"\bconst\b|&&?|\*|\bFullPhysics::|\bboost::shared_ptr<|\bstd::shared_ptr<", " ", t)
    t = re.sub(r"\s+", " ", t).strip()
    while t.endswith(">") and t.count(">") > t.count("<"):
        t = t[:-1].strip()
    if re.fullmatch(INTS, t):
        return [1, 0], [0, -1, 5, 1000] if SMALL else [0, -1, 5, 1000000, 2**31 - 1, -(2**31)]
    if t in ("double", "float"):
        return [1.0], [0.0, -1.0, float("nan"), float("inf"), 1e300, 1e-300]
    if t == "bool":
        return [True], [False]
    if t in ("std::string", "char", "std::filesystem::path"):
        return ["x", "m"], ["", "no_such_dir/no_such_file", "y" * 3000, "{}%s%n"]
    m = re.match(r"blitz::Array< (\w+(?: \w+)?),(\d+) >", t)
    if m:
        r = int(m.group(2))
        dt = {"double": float, "float": np.float32, "int": np.int32, "bool": bool}.get(m.group(1), np.int32)
        sh = (3,) * r if r < 4 else (2,) * r
        deg = [np.zeros((0,) * r, dt), np.ones((1,) * r, dt), np.ones((2,) + (5,) * (r - 1), dt)]
        if dt in (float, np.float32):
            deg += [np.full(sh, np.nan, dt), np.full(sh, -1.0, dt), np.zeros(sh, dt)]
            deg += [np.full(sh, 1e300 if dt is float else 1e38, dt)]
            ok = np.arange(1.0, 1 + np.prod(sh)).reshape(sh).astype(dt)
        else:
            ok = np.ones(sh, dt)
            deg += [np.zeros(sh, dt)] + ([np.full(sh, 1000, dt), np.full(sh, -1, dt)] if dt is not bool else [])
        return [ok], deg
    if t.startswith("blitz::Range"):
        return [slice(0, 2), slice(None)], [slice(0, 1000), slice(-5, 1), slice(5, 2), slice(0, 0)]
    m = re.match(r"std::vector< (.*?)(?:,std::allocator.*)? ?>?$", t)
    if m:
        ok, _ = values(m.group(1))
        name = re.sub(r"\W", "", m.group(1))
        c = classes.get("vector_" + name) or getattr(rf, "vector_" + name, None)
        res, deg = [[ok[0]] * 3, [ok[0]]] if ok else [[]], [[], [None]]
        if c:
            conv = []
            for x in [*res, []]:
                with contextlib.suppress(Exception):
                    conv.append(c(x))
            res, deg = conv[:-1] + res, conv[-1:] + deg
        return res, deg
    global TEMPLATES
    if TEMPLATES is None:
        TEMPLATES = {} if MODULE else templates()
    if t in TEMPLATES:
        return TEMPLATES[t]
    m = re.match(r"(\w+)< (\w+)(?:,(\d+))? >", t)
    if m:
        if "Observer" + m.group(2) in classes and m.group(1) == "Observer":
            return values("Observer" + m.group(2))
        name = "_".join(x for x in m.groups() if x)
        if name not in classes and hasattr(rf, name):
            classes[name] = getattr(rf, name)
        t = name
    if t in classes:
        good, d = subclass_object(t), default(t)
        if d is not None:
            DEFAULTS.add(id(d))
            _made.setdefault("default " + t, d)
        ok = [x for x in (good, d) if x is not None]
        # the same class with other contents
        more = {"Unit": ["K", "sr"], "AutoDerivative_double": [], "DoubleWithUnit": []}.get(t, [])
        return ok or ([None] if NONE else []), [*([None] if NONE else []), *([d] if d is not None and good is not None else []), *(classes[t](u) for u in more)]
    if "::" in t or t == "?":  # an enum: SWIG takes any integer
        return [0, 1], [1, 2, -1, 99]
    return ([None] if NONE else []), []


def short(v):
    if isinstance(v, np.ndarray):
        return f"arr{v.shape}{v.flat[0] if v.size else ''}".replace(" ", "")
    if isinstance(v, (int, float, bool, str, type(None), list, slice)):
        return repr(v)[:30]
    return type(v).__name__ + ("@default" if id(v) in DEFAULTS else "@")


# not framework's own "Out of range error", which every build has
RANGE = re.compile(r"blitz|precondition|BZ_", re.IGNORECASE)


def targets(cname):
    """[(label, kind, name)] of the class's own functions."""
    c = classes[cname]
    res = [(cname + "()", "init", None)]
    for m, raw in sorted(vars(c).items()):
        if (m.startswith("__") and m not in ("__call__", "__getitem__", "__setitem__")) or m in ("thisown", "print_parent"):
            continue
        if m.startswith("_") and not m.startswith("__"):
            continue
        if isinstance(raw, property):
            if raw.fset:
                res.append((f"{cname}.{m}=", "set", m))
        elif isinstance(raw, staticmethod):
            res.append((f"{cname}.{m}", "static", m))
        elif callable(raw) and not isinstance(raw, type):
            res.append((f"{cname}.{m}", "method", m))
    return res


def child(cname, kind, name, prev, only, w):
    """Runs the calls of one function; writes CALL and result lines to w."""
    os.setsid()
    os.close(0)
    d = tempfile.mkdtemp(dir=OUT)
    os.chdir(d)
    log = os.open(os.path.join(OUT, "stderr.log"), os.O_WRONLY | os.O_CREAT | os.O_APPEND)
    os.dup2(log, 1)
    os.dup2(log, 2)
    with open("/proc/self/statm") as fh:
        now = int(fh.read().split()[0]) * resource.getpagesize()
    if not SMALL:  # the sanitizers reserve terabytes
        resource.setrlimit(resource.RLIMIT_AS, (now + (GROW << 30),) * 2)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    resource.setrlimit(resource.RLIMIT_FSIZE, (1 << 28, 1 << 28))
    o = None
    if kind == "init":
        f, nself = classes[cname], 0
    elif kind == "static":
        f, nself = getattr(classes[cname], name), 0
    else:
        o = make(cname)
        if o is None:
            w.write("NOOBJECT\n")
            w.flush()
            os._exit(0)
        if kind == "method":
            f, nself = getattr(o, name), 1
        else:
            setter = getattr(classes[cname], "_" + name + "_set", None) or getattr(classes[cname], "_v_" + name, None)
            nself = 1

            def f(*a):
                if setter is not None and len(a) != 1:
                    return setter(o, *a)
                setattr(o, name, *a)
                return None

    def call(si, a):
        key = f"{si}:" + ",".join(short(x) for x in a).replace(" ", "")
        if key in prev:
            return prev[key]
        if only is not None and key != only:
            return None
        w.write(f"CALL {key}\n")
        w.flush()
        signal.alarm(ALARM)
        try:
            r = f(*a)
            if not isinstance(r, np.ndarray):
                str(r)
            if o is not None:
                str(o)
            res = "ok"
        except TypeError as e:
            res = "type" if "argument" in str(e) or "overloaded" in str(e) else "exc TypeError " + str(e)
        except BaseException as e:
            res = f"exc {type(e).__name__} {e}"
        signal.alarm(0)
        w.write("RES " + res[:600].replace("\n", " ") + "\n")
        w.flush()
        return res

    for si, sig in enumerate(signatures(f, nself)):
        vs = [values(t) for t in sig]
        if not all(v[0] for v in vs):
            w.write(f"NOARG {[t for t, v in zip(sig, vs, strict=True) if not v[0]]}\n")
            continue
        base = None
        for c in itertools.islice(itertools.product(*[v[0] for v in vs]), 12):
            r = call(si, list(c))
            if r == "ok" or (base is None and r != "type"):
                base = list(c)
            if r == "ok":
                break
        if base is None:
            base = [v[0][0] for v in vs]
        for i, v in enumerate(vs):
            for x in v[1]:
                a = list(base)
                a[i] = x
                call(si, a)
    w.write("DONE\n")
    w.flush()
    os.chdir(OUT)
    shutil.rmtree(d, ignore_errors=True)
    os._exit(0)


def fork(cname, kind, name, prev, only):
    """(lines, exit status) of a forked child."""
    # One fork at a time, so that no other child inherits this pipe's end
    with FORK:
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:
            try:
                os.close(r)
                child(cname, kind, name, prev, only, os.fdopen(w, "w"))
            finally:
                os._exit(77)
        os.close(w)
    with os.fdopen(r, errors="replace") as fh:
        text = fh.read()
    _, st = os.waitpid(pid, 0)
    return text.splitlines(), st


def one(t):
    label, kind, name = t[1]
    cname = t[0]
    calls, ends, prev = [], [], {}
    for _ in range(60):
        lines, st = fork(cname, kind, name, prev, None)
        cur = None
        for ln in lines:
            if ln.startswith("CALL "):
                cur = ln[5:]
            elif ln.startswith("RES ") and cur:
                calls.append((label, cur, ln[4:]))
                prev[cur] = ln[4:]
                cur = None
            elif ln.startswith("NOARG "):
                noarg.update(re.findall(r"'([^']*)'", ln))
            elif ln == "NOOBJECT":
                return label, calls, ends, True
        if lines and lines[-1] == "DONE":
            break
        how = "CRASH " + signal.Signals(st & 127).name if st & 127 else f"EXIT {st >> 8}"
        if st & 127 == signal.SIGALRM:
            how = "SLOW"
        if cur is None:
            ends.append((how, label, "(outside a call)", ""))
            break
        alone, _ = fork(cname, kind, name, {}, cur)
        same = "alone too" if not alone or alone[-1] != "DONE" else "not alone"
        ends.append((how, label, cur, same))
        calls.append((label, cur, how))
        prev[cur] = how
    return label, calls, ends, False


def main():
    names = args or sorted(n for n in classes if n != "SwigPyObject")
    values("int"), values("ArrayAd< double,1 >")
    for n in names:  # made before the forks, so that they share them
        obj(n)
        default(n)
    none = [n for n in names if obj(n) is None]
    if LIST:
        print(len(names), "classes; no object (only constructors and static functions tried):", " ".join(none))
        return 0
    work = [(n, t) for n in names for t in targets(n)]
    t0 = time.time()
    # threads only wait for the forked processes; a fork from a thread is
    # safe here because no other thread runs library code
    with concurrent.futures.ThreadPoolExecutor(JOBS) as ex:
        res = list(ex.map(one, work))
    ncall = sum(len(r[1]) for r in res)
    kinds = collections.Counter(c[2].split(" ")[0] for r in res for c in r[1])
    with open(os.path.join(OUT, "calls.txt"), "w") as fh:
        for r in res:
            for c in r[1]:
                fh.write("\t".join(c) + "\n")
    with open(os.path.join(OUT, "report.txt"), "w") as fh:
        for r in res:
            for e in r[2]:
                fh.write(" | ".join(e) + "\n")
            for c in r[1]:
                if c[2].startswith("exc") and RANGE.search(c[2]):
                    fh.write("RANGE | " + " | ".join(c)[:400] + "\n")
    for d in glob.glob(os.path.join(OUT, "tmp*")):
        shutil.rmtree(d, ignore_errors=True)
    empty = [r[0] for r in res if not r[1] and not r[3]]
    print(f"{len(names)} classes, {len(work)} functions, {ncall} calls in {time.time() - t0:.0f} s: {dict(kinds)}")
    print(f"{len(none)} classes without an object; {len(empty)} functions never called (signature not found or no arguments to give)")
    with open(os.path.join(OUT, "never_called.txt"), "w") as fh:
        fh.write("no object: " + " ".join(none) + "\nnever called: " + " ".join(empty) + "\n")
        fh.write("no value for: " + "; ".join(f"{k} ({v})" for k, v in noarg.most_common()) + "\n")
    for r in res:
        for e in r[2]:
            print(" | ".join(e))
    return 0


sys.exit(main())
