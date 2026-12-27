# Arrays across the SWIG boundary (plan FT3(g)): the numpy <-> blitz::Array
# typemaps of lib/swig_rules/include/swig_array.i and swig_array_inc.i.
#
# What the typemaps do (read from the .i files and checked below):
#   in:  np.asarray(obj, dtype) of the element type (a copy if the dtype
#        differs, none otherwise), then a blitz::Array on the numpy data with
#        its strides. Then the wrapped function copies or keeps a reference.
#   out: a numpy array on the blitz data, read-only for a value or a const
#        reference (the writable typemap for a non-const reference is used by
#        no wrapped function), with the blitz::Array kept as its base.
#
# The wrapped functions that take and return an array of each element type
# and rank are the setter/getter pairs of the LIDORT and VLIDORT interface
# structures: bool 1-2, int 1-2, double 1-6 (REPS). float 1-4 is in
# ArrayWithUnit_float_N; short, ushort, uint, char, uchar and the ranks 7 and
# 8 have typemaps but no wrapped function that uses them (UNUSED below).
# ArrayAd and ArrayWithUnit are tested below; blitz::Array<AutoDerivative, N>
# has no numpy typemap at all.
import gc
import os
import subprocess
import sys
import textwrap
import warnings

import numpy as np
import pytest
from refractor import framework as rf
from test_support import *
from test_support.crash_support import assert_crashed, skip_under_asan

HERE = os.path.dirname(os.path.abspath(__file__))

# (element type, rank, class, accessor name, shape)
REPS = [
    ("bool", 1, rf.Brdf_Sup_Inputs, "bs_lambertian_kernel_flag", (4,)),
    ("bool", 2, rf.Brdf_Linsup_Inputs, "bs_do_kernel_params_wfs", (4, 4)),
    ("int", 1, rf.Brdf_Sup_Inputs, "bs_which_brdf", (4,)),
    ("int", 2, rf.VLidort_Main_Outputs, "ts_vza_offsets", (8, 1)),
    ("double", 1, rf.Brdf_Sup_Inputs, "bs_beam_szas", (4,)),
    ("double", 2, rf.Brdf_Sup_Inputs, "bs_brdf_parameters", (4, 4)),
    ("double", 3, rf.Brdf_Sup_Outputs, "bs_dbounce_brdfunc", (4, 3, 4)),
    ("double", 4, rf.Brdf_Linsup_Outputs, "bs_ls_dbounce_brdfunc", (7, 4, 3, 4)),
    ("double", 5, rf.Lidort_Linatmos, "ts_flux_diffuse_profwf", (7, 70, 5, 4, 2)),
    ("double", 6, rf.VLidort_Linprof, "ts_profilewf", (7, 70, 2, 8, 4, 2)),
]
# The shapes above are the default build's; some depend on the RT codes'
# compile-time maxima (the multiview build has ts_vza_offsets (8, 5)), so the
# tests use the shape the object reports in this build.
REPS = [(t, d, c, n, tuple(getattr(c(), n)().shape)) for t, d, c, n, _ in REPS]
DTYPE = {"bool": np.bool_, "int": np.int32, "double": np.float64}
UNUSED = ["float(1-4) other than ArrayWithUnit_float_N", "short", "ushort", "uint", "char", "uchar", "rank 7", "rank 8"]
IDS = [f"{t}{d}" for t, d, _, _, _ in REPS]


def values(typ, shape):
    n = int(np.prod(shape))
    a = np.arange(n).reshape(shape)
    if typ == "bool":
        return a % 2 == 0
    return (a + 1).astype(DTYPE[typ])


def put(rep, arr):
    typ, dim, cls, name, shape = rep
    o = cls()
    getattr(o, name)(arr)
    return o, getattr(o, name)()


reps = pytest.mark.parametrize("rep", REPS, ids=IDS)


# Origin: plan FT3(g)
@reps
def test_c_order_roundtrip(rep):
    typ, dim, cls, name, shape = rep
    v = values(typ, shape)
    o, r = put(rep, v)
    assert r.dtype == DTYPE[typ]
    assert r.shape == shape
    assert np.array_equal(r, v)


# Origin: plan FT3(g)
@reps
def test_fortran_order_input(rep):
    typ, dim, cls, name, shape = rep
    v = values(typ, shape)
    f = np.asfortranarray(v)
    o, r = put(rep, f)
    assert np.array_equal(r, v)


# Origin: plan FT3(g)
@reps
def test_strided_input(rep):
    typ, dim, cls, name, shape = rep
    v = values(typ, shape)
    # every second element of the last axis, and of the first axis
    wide = np.zeros(shape[:-1] + (2 * shape[-1],), dtype=v.dtype)
    wide[..., ::2] = v
    o, r = put(rep, wide[..., ::2])
    assert np.array_equal(r, v)
    tall = np.zeros((2 * shape[0],) + shape[1:], dtype=v.dtype)
    tall[::2] = v
    o, r = put(rep, tall[::2])
    assert np.array_equal(r, v)


# Origin: plan FT3(g)
@reps
def test_negative_stride_and_transposed_input(rep):
    typ, dim, cls, name, shape = rep
    v = values(typ, shape)
    o, r = put(rep, v[::-1][::-1])
    assert np.array_equal(r, v)
    rev = v[::-1].copy()
    o, r = put(rep, rev[::-1])
    assert np.array_equal(r, v)
    if dim > 1:
        # a transposed view whose transpose has the right shape
        o, r = put(rep, np.ascontiguousarray(v).T.copy().T)
        assert np.array_equal(r, v)


# Origin: plan FT3(g)
@reps
def test_read_only_input_is_accepted(rep):
    typ, dim, cls, name, shape = rep
    v = values(typ, shape)
    v.flags.writeable = False
    o, r = put(rep, v)
    assert np.array_equal(r, v)


# Origin: plan FT3(g)
@reps
def test_input_is_copied_not_aliased(rep):
    typ, dim, cls, name, shape = rep
    v = values(typ, shape)
    o, r = put(rep, v)
    v[...] = 0 if typ != "bool" else False
    assert np.array_equal(getattr(o, name)(), values(typ, shape))


# Origin: plan FT3(g)
@reps
def test_returned_array_properties(rep):
    typ, dim, cls, name, shape = rep
    o, r = put(rep, values(typ, shape))
    # read-only, not owning its data, the blitz array is its base
    assert not r.flags.writeable
    assert not r.flags.owndata
    assert r.base is not None
    with pytest.raises(ValueError):
        r.flat[0] = r.flat[0]
    # the same data each time the getter is called, and a view of the C++ array
    r2 = getattr(o, name)()
    assert np.array_equal(r, r2)
    # the layout of the Fortran structure's array is kept (column major, except
    # for the logical 2-d array, which is row major), never a copy into another order
    assert r.flags.f_contiguous or r.flags.c_contiguous
    if dim == 1:
        assert r.flags.c_contiguous and r.flags.f_contiguous


# What happens today for the wrong rank: TypeError (no overload matches)
# Origin: plan FT3(g)
@reps
def test_wrong_rank_is_a_type_error(rep):
    typ, dim, cls, name, shape = rep
    o = cls()
    v = values(typ, shape)
    for bad in (v[0] if dim > 1 else v.reshape(shape + (1,)), v.reshape(shape + (1,)), np.array(v.flat[0])):
        with pytest.raises(TypeError):
            getattr(o, name)(bad)
    # unchanged by the failed calls
    assert getattr(o, name)().shape == shape


# An array passed by value has its own typemap, which set the TypeError but
# then went on with a null numpy object (a crash for input numpy can't
# convert). StateMappingScale's constructor has no overload, so no typecheck
# runs before the typemap.
# Origin: plan F0 step 10
def test_wrong_input_to_an_array_by_value_is_a_type_error():
    for bad in ("not an array", [1.0, "x"], np.zeros((2, 2)), np.array(1.0), object()):
        with pytest.raises(TypeError, match="expecting type  Array<double,1>"):
            rf.StateMappingScale(1.0, bad)
    # and the next call works
    assert np.array_equal(rf.StateMappingScale(1.0, [2.0, 3.0]).scalee, [2.0, 3.0])


# What happens today for the wrong dtype. The input is converted by
# np.asarray(obj, dtype), without checks of the value: an int or float array
# for a double is exact, but a complex loses its imaginary part with a
# ComplexWarning, a float for an int truncates (a NaN or a big value gives
# INT_MIN) and an int for a bool is nonzero.
# Origin: plan FT3(g)
def test_wrong_dtype_into_double_is_converted():
    rep = REPS[4]
    shape = (4,)
    for src in (np.array([1, 2, 3, 4]), np.array([1, 2, 3, 4], dtype=np.float32), np.array([1, 2, 3, 4], dtype=np.uint8),
                [1, 2, 3, 4], (1.0, 2, 3, 4), np.array([True, True, False, True], dtype=object).astype(float)):
        o, r = put(rep, src)
        assert r.dtype == np.float64
        assert np.array_equal(r, np.asarray(src, dtype=float))
    o, r = put(rep, np.array([True, False, True, True]))
    assert list(r) == [1.0, 0.0, 1.0, 1.0]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        o, r = put(rep, np.array([1 + 2j, 2, 3, 4]))
    assert list(r) == [1.0, 2.0, 3.0, 4.0]
    assert any("Casting complex values to real discards the imaginary part" in str(x.message) for x in w)


# Origin: plan FT3(g)
def test_wrong_dtype_is_rejected_when_numpy_cannot_convert():
    rep = REPS[4]
    o = rf.Brdf_Sup_Inputs()
    for bad in (np.array(["a", "b", "c", "d"]), None, 3.0, "abc", object()):
        with pytest.raises((TypeError, ValueError)):
            o.bs_beam_szas(bad)
    # but an object array is converted element by element: None is NaN
    o.bs_beam_szas(np.array([None, 1, 2, 3]))
    r = o.bs_beam_szas()
    assert np.isnan(r[0]) and list(r[1:]) == [1.0, 2.0, 3.0]


# Origin: plan FT3(g)
def test_wrong_dtype_into_int_truncates_and_wraps():
    rep = REPS[2]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        o, r = put(rep, np.array([1.9, -2.5, 3e10, np.nan]))
        assert list(r[:2]) == [1, -2]
        # out of range is INT_MIN, not an error
        assert list(r[2:]) == [-2147483648, -2147483648]
        o, r = put(rep, np.array([2 ** 40 + 5, 1, 2, 3], dtype=np.int64))
        assert list(r) == [5, 1, 2, 3]  # wrapped


# Origin: plan FT3(g)
def test_wrong_dtype_into_bool_is_nonzero():
    rep = REPS[0]
    o, r = put(rep, np.array([2, 0, -1, 0.5]))
    assert list(r) == [True, False, True, True]


# bug 66: the setters of the LIDORT, VLIDORT and 2stream interface
# classes copied into the existing array without checking the shape: Blitz ended
# the process in a Debug build, and another build read past the end of the smaller array.
# Origin: plan FT3(g)
@pytest.mark.parametrize("n", [2, 7])
def test_setter_with_the_wrong_shape(n):
    inp = rf.Brdf_Sup_Inputs()
    before = np.array(inp.bs_beam_szas())
    with pytest.raises(RuntimeError, match=rf"bs_beam_szas: the array given has the shape \(?{n}\)?, it must be"):
        inp.bs_beam_szas(np.arange(float(n)))
    assert np.array_equal(inp.bs_beam_szas(), before)
    inp.bs_beam_szas(np.arange(float(len(before))))
    assert np.array_equal(inp.bs_beam_szas(), np.arange(float(len(before))))


# A logical array may be given shorter than the Fortran one, not longer
def test_logical_setter_that_does_not_fit():
    inp = rf.Brdf_Sup_Inputs()
    n = len(inp.bs_lambertian_kernel_flag())
    inp.bs_lambertian_kernel_flag(np.array([True]))
    assert inp.bs_lambertian_kernel_flag()[0]
    with pytest.raises(RuntimeError, match=f"has {n + 1} elements, there is room for {n}"):
        inp.bs_lambertian_kernel_flag(np.ones(n + 1, dtype=bool))


# bug 68: crash. The arrays of the Fortran structures point to memory
# the C++ object frees when it is destroyed (link_blitz_arrays() makes them
# with neverDeleteData, lidort_interface_types.h:1727-, and the destructor
# calls the Fortran *_destroy), and the numpy array returned keeps only a
# non-owning blitz::Array as its base. A numpy array that outlives its object
# reads freed memory: for a block big enough to be unmapped it segfaults.
# Changed 2026-12-08: any crash (an address sanitizer build reports the use
# after free instead of the SIGSEGV).
# Origin: plan FT3(g)
def test_array_returned_from_a_fortran_structure_outlives_it_and_crashes():
    skip_under_asan("the numpy array")
    r = subprocess.run([sys.executable, "-c", textwrap.dedent("""
        import gc
        import refractor.framework as rf
        o = rf.VLidort_Linprof()
        a = o.ts_profilewf()
        del o
        gc.collect()
        a.sum()
        """)], capture_output=True, text=True)
    assert_crashed(r)


# Origin: plan FT3(g)
def test_array_returned_from_a_python_owned_object_outlives_it():
    a = rf.ArrayAd_double_2(np.arange(6.0).reshape(2, 3), np.ones((2, 3, 2)))
    val, jac = a.value, a.jacobian
    del a
    gc.collect()
    junk = [np.full(100000, -1.0) for _ in range(20)]
    assert np.array_equal(val, np.arange(6.0).reshape(2, 3))
    assert jac.shape == (2, 3, 2) and np.all(jac == 1.0)
    del junk
    # the same for ArrayWithUnit and a SpectralRange
    awu = rf.ArrayWithUnit_double_1(np.arange(3.0), "m")
    v = awu.value
    del awu
    gc.collect()
    assert list(v) == [0.0, 1.0, 2.0]
    sr = rf.SpectralRange(np.arange(3.0), rf.Unit("cm^-1"))
    d = sr.data
    del sr
    gc.collect()
    assert list(d) == [0.0, 1.0, 2.0]


# Origin: plan FT3(g)
def test_input_numpy_array_can_be_deleted_after_the_call():
    x = np.arange(3.0)
    sr = rf.SpectralRange(x, rf.Unit("cm^-1"))
    x[0] = 99.0
    del x
    gc.collect()
    junk = [np.full(3, -5.0) for _ in range(100)]
    # a copy: neither the changed nor the freed input shows
    assert list(sr.data) == [0.0, 1.0, 2.0]
    del junk


# ArrayAd -----------------------------------------------------------------

AD = {d: getattr(rf, f"ArrayAd_double_{d}") for d in (1, 2, 3, 4)}


# Origin: plan FT3(g)
@pytest.mark.parametrize("dim", [1, 2, 3, 4])
def test_array_ad_value_and_jacobian_roundtrip(dim):
    shape = (3,) * dim
    v = np.arange(3.0 ** dim).reshape(shape)
    j = np.arange(3.0 ** dim * 2).reshape(shape + (2,))
    for vv, jj in ((v, j), (np.asfortranarray(v), np.asfortranarray(j))):
        a = AD[dim](vv, jj)
        assert np.array_equal(a.value, v)
        assert np.array_equal(a.jacobian, j)
        assert a.number_variable == 2
        assert not a.value.flags.writeable
    # strided
    wide = np.zeros(shape[:-1] + (6,))
    wide[..., ::2] = v
    a = AD[dim](wide[..., ::2])
    assert np.array_equal(a.value, v)
    # no jacobian: a constant array
    assert a.number_variable == 0 and a.is_constant
    # a list is converted
    assert np.array_equal(AD[dim](v.tolist()).value, v)
    # wrong rank of value or jacobian
    with pytest.raises(TypeError):
        AD[dim](v, v)
    with pytest.raises(TypeError):
        AD[dim](v.reshape(shape + (1,)))
    with pytest.raises(TypeError):
        AD[dim](np.array(1.0))


# The first axes of the jacobian must be the shape of the value; an empty
# jacobian (no variables) is accepted whatever its leading shape.
# Origin: plan FT3(g), F0 step 9, bug 17
def test_array_ad_jacobian_of_the_wrong_shape_is_rejected():
    with pytest.raises(RuntimeError, match="Jacobian"):
        rf.ArrayAd_double_1(np.arange(3.0), np.zeros((4, 2)))
    with pytest.raises(RuntimeError, match="Jacobian"):
        rf.ArrayAd_double_2(np.zeros((2, 3)), np.zeros((2, 4, 1)))
    with pytest.raises(RuntimeError, match="Jacobian"):
        rf.ArrayAd_double_3(np.zeros((2, 3, 4)), np.zeros((2, 3, 5, 1)))
    a = rf.ArrayAd_double_1(np.arange(3.0), np.zeros((3, 0)))
    assert a.is_constant and a.number_variable == 0
    a = rf.ArrayAd_double_1(np.arange(3.0), np.zeros((0, 0)))
    assert a.is_constant and list(a.value) == [0.0, 1.0, 2.0]
    a = rf.ArrayAd_double_2(np.zeros((2, 3)), np.ones((2, 3, 2)))
    assert a.number_variable == 2


# np.asarray(a) is the object array of AutoDerivative.
# Origin: plan FT3(g), F0 step 9, bug 67
@pytest.mark.parametrize("dim", [1, 2, 3])
def test_array_ad_as_numpy_object_array(dim):
    a = AD[dim](np.arange(2.0 ** dim).reshape((2,) * dim), np.ones((2,) * dim + (1,)))
    arr = np.asarray(a)
    assert arr.dtype == object and arr.shape == (2,) * dim
    assert arr.flat[-1].value == 2.0 ** dim - 1


# Origin: plan FT3(g)
def test_array_ad_rank_4_has_no_numpy_object_array():
    a = AD[4](np.zeros((2, 2, 2, 2)))
    with pytest.raises((IndexError, AttributeError)):
        np.asarray(a)


# An index outside the array, negative or too large, raises IndexError
# for each rank, when reading and when writing. In a subprocess: before the
# check a Debug build aborted on Blitz's range check.
# Origin: plan FT3(g), F0 step 9, bug 16
def test_array_ad_index_out_of_range_raises():
    r = subprocess.run([sys.executable, "-c", textwrap.dedent("""
        import numpy as np
        import refractor.framework as rf
        ad = rf.AutoDerivativeDouble(1.0)
        res = []
        for dim in (1, 2, 3, 4):
            a = getattr(rf, f"ArrayAd_double_{dim}")(np.zeros((2,) * dim), np.ones((2,) * dim + (1,)))
            for bad in (-1, 2):
                for k in range(dim):
                    idx = [0] * dim
                    idx[k] = bad
                    for what in ("read", "write"):
                        try:
                            if what == "read":
                                a.read(*idx)
                            else:
                                a.write(*idx, ad)
                            res.append(f"{dim} {idx} {what}: no error")
                        except IndexError:
                            pass
            # through [] as well
            for bad in (-1, 2):
                try:
                    a[(bad,) + (0,) * (dim - 1) if dim > 1 else bad]
                    res.append(f"{dim} [{bad}]: no error")
                except IndexError:
                    pass
        # the last valid index works
        a = rf.ArrayAd_double_2(np.arange(4.0).reshape(2, 2), np.ones((2, 2, 1)))
        assert a[1, 1].value == 3.0
        a[1, 1] = ad
        assert a[1, 1].value == 1.0
        print("|".join(res) if res else "ok")
        """)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.strip() == "ok"


# Origin: plan FT3(g)
def test_array_ad_slice_and_element_access():
    a = AD[1](np.arange(4.0), np.arange(8.0).reshape(4, 2))
    s = a[1:3]
    assert np.array_equal(s.value, [1.0, 2.0])
    assert np.array_equal(s.jacobian, [[2.0, 3.0], [4.0, 5.0]])
    assert a[2].value == 2.0
    assert list(a[2].gradient) == [4.0, 5.0]
    with pytest.raises(IndexError):
        a[4]


# blitz::Array<AutoDerivative<double>, N> -------------------------------------

# Origin: plan FT3(g)
def test_auto_derivative_array_has_no_numpy_typemap():
    # ArrayAd's constructor from blitz::Array<AutoDerivative<double>, 1> can only be given the
    # wrapped ArrayAutoDerivative_double_1 object, not a numpy object array or a list of values
    ad = [rf.AutoDerivativeDouble(float(i), np.array([1.0, 0.0])) for i in range(3)]
    arr = np.empty(3, dtype=object)
    arr[:] = ad
    with pytest.raises(TypeError):
        rf.ArrayAd_double_1(arr)
    with pytest.raises(TypeError):
        rf.ArrayAd_double_1(ad)
    # np_to_array_ad does the conversion in Python, up to rank 3
    r = rf.np_to_array_ad(arr)
    assert np.array_equal(r.value, [0.0, 1.0, 2.0])
    assert np.array_equal(r.jacobian, [[1.0, 0.0]] * 3)
    four = np.empty((1, 1, 1, 1), dtype=object)
    four[...] = ad[0]
    with pytest.raises(IndexError):
        rf.np_to_array_ad(four)
    # the wrapped array object
    x = rf.ArrayAutoDerivative_double_1(3)
    assert x.size() == 3
    x.write(1, ad[1])
    assert x.read(1).value == 1.0
    assert x.read(1).gradient[0] == 1.0


# ArrayWithUnit and ArrayAdWithUnit ------------------------------------------

AWU = [(t, d) for t in ("double", "float") for d in (1, 2, 3, 4)]


# Origin: plan FT3(g)
@pytest.mark.parametrize("t,dim", AWU)
def test_array_with_unit_roundtrip(t, dim):
    cls = getattr(rf, f"ArrayWithUnit_{t}_{dim}")
    dt = np.float64 if t == "double" else np.float32
    shape = (2,) * dim
    v = np.arange(2.0 ** dim).reshape(shape).astype(dt)
    for vv in (v, np.asfortranarray(v)):
        a = cls(vv, "m")
        assert a.value.dtype == dt
        assert np.array_equal(a.value, v)
        assert not a.value.flags.writeable
        assert a.units.name == "m"
    wide = np.zeros(shape[:-1] + (4,), dtype=dt)
    wide[..., ::2] = v
    assert np.array_equal(cls(wide[..., ::2], "m").value, v)
    # an array of the other float type is converted
    other = v.astype(np.float32 if t == "double" else np.float64)
    assert np.array_equal(cls(other, "m").value, v)
    with pytest.raises(TypeError):
        cls(v.reshape(shape + (1,)), "m")


# Origin: plan FT3(g)
@pytest.mark.parametrize("dim", [1, 2, 3, 4])
def test_array_ad_with_unit_roundtrip(dim):
    cls = getattr(rf, f"ArrayAdWithUnit_double_{dim}")
    shape = (2,) * dim
    v = np.arange(2.0 ** dim).reshape(shape)
    a = cls(AD[dim](np.asfortranarray(v), np.ones(shape + (2,))), "m")
    assert np.array_equal(a.value.value, v)
    assert a.value.jacobian.shape == shape + (2,)
    assert a.units.name == "m"


# Several arrays out, and a list of arrays in and out --------------------------

# Origin: plan FT3(g)
def test_arrays_returned_through_output_arguments():
    ml = rf.NLLSMaxLikelihood(rf.MeyerMLProblem(np.array([1.0, 2.0, 3.0]), np.ones(3)))
    x = np.array([0.02, 4000.0, 250.0])
    res, jac = ml.residual_jacobian_x(x)
    assert res.shape == (3,) and jac.shape == (3, 3)
    assert not res.flags.writeable
    assert np.array_equal(ml.residual_x(x), res)
    assert np.array_equal(ml.jacobian_x(x), jac)
    # the input in any layout, as a list and with a wrong dtype
    big = np.zeros(6)
    big[::2] = x
    assert np.array_equal(ml.residual_x(big[::2]), res)
    assert np.array_equal(ml.residual_x(list(x)), res)
    assert np.array_equal(ml.residual_x(np.asfortranarray(x)), res)
    # a wrong length is an exception from the class
    with pytest.raises(RuntimeError):
        ml.residual_x(np.array([1.0, 2.0]))


# Origin: plan FT3(g)
def test_list_of_arrays_in_and_out():
    rng = np.random.default_rng(1)
    data = [rng.random((4, 3)) for _ in range(3)]
    ref = rf.PCAEigenSolverGeneric(data, 2)
    # elements in any layout and dtype
    wide = rng.random((4, 6))
    mixed = [data[0], np.asfortranarray(data[1]), data[2].astype(np.float32).astype(float)]
    s = rf.PCAEigenSolverGeneric(mixed, 2)
    assert np.allclose(s.data_mean()[0], ref.data_mean()[0])
    strided = [wide[:, ::2]] + data[1:]
    assert rf.PCAEigenSolverGeneric(strided, 2).principal_components().shape == (2, 3)
    # out: a list of numpy arrays, each read-only
    means = ref.data_mean()
    assert isinstance(means, list) and len(means) == 3 and all(isinstance(m, np.ndarray) for m in means)
    assert not means[0].flags.writeable
    props = ref.eof_properties()
    assert isinstance(props, list) and props[0].shape == (4, 2)
    # errors name the element
    for bad in ([np.ones(3)], [np.ones((2, 2, 2))], "abc", 5, [[1, 2], [3, 4]], [data[0], np.ones(4)]):
        with pytest.raises(TypeError, match="iter_to_vector_of_arrays"):
            rf.PCAEigenSolverGeneric(bad, 2)
