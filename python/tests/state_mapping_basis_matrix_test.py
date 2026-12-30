import numpy as np
import pytest

import refractor.framework as rf

# Origin: plan FD2 (DR22), the constructors that were refractor-muses'


@pytest.mark.parametrize("decreasing", [False, True])
@pytest.mark.parametrize("log_interp", [False, True])
def test_from_x_subset(log_interp, decreasing):
    x = np.array([1.0, 2.0, 5.0, 10.0, 40.0, 100.0, 300.0, 1000.0])
    if decreasing:
        x = x[::-1]
    ind = np.array([0, 3, 4, 7])
    m = rf.StateMappingBasisMatrix.from_x_subset(x, ind, log_interp=log_interp)
    assert m.retrieval_size(8) == 4
    z = np.array([1.0, 3.0, -2.0, 7.0])
    f = np.log if log_interp else np.asarray
    order = np.argsort(x[ind])
    expect = np.interp(f(x), f(x[ind])[order], z[order])
    full = m.mapped_state(rf.ArrayAd_double_1(z))
    assert full.value == pytest.approx(expect, abs=1e-12)
    # and back
    assert m.retrieval_state(full).value == pytest.approx(z, abs=1e-12)


def test_from_x_subset_outside_is_zero():
    x = np.arange(1.0, 7.0)
    m = rf.StateMappingBasisMatrix.from_x_subset(x, np.array([1, 3]))
    full = m.mapped_state(rf.ArrayAd_double_1(np.array([1.0, 1.0]))).value
    assert full == pytest.approx([0, 1, 1, 1, 0, 0])


def test_from_x_subset_exclude_gap():
    x = np.array([100.0, 110.0, 120.0, 150.0, 200.0, 210.0, 220.0])
    ind = np.array([0, 2, 4, 6])
    m = rf.StateMappingBasisMatrix.from_x_subset_exclude_gap(x, ind, log_interp=False, gap_threshold=50.0)
    full = m.mapped_state(rf.ArrayAd_double_1(np.ones(4))).value
    # 150 is between 120 and 200, 80 apart
    assert full == pytest.approx([1, 1, 1, 0, 1, 1, 1])
    with pytest.raises(ValueError, match="increasing"):
        rf.StateMappingBasisMatrix.from_x_subset_exclude_gap(x[::-1], ind)


def test_from_x_subset_errors():
    x = np.arange(1.0, 7.0)
    for ind, message in (([2], "at least 2"), ([-1, 2], "index 1"), ([2, 2], "duplicates"), ([3, 1], "order")):
        with pytest.raises(ValueError, match=message):
            rf.StateMappingBasisMatrix.from_x_subset(x, np.array(ind))


def test_subclass_makes_its_own_type():
    class Sub(rf.StateMappingBasisMatrix):
        pass

    assert type(Sub.from_x_subset(np.arange(1.0, 4.0), np.array([0, 2]))) is Sub
