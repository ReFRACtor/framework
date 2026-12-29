import pickle

import pytest
import refractor.framework as rf


# Origin: review pass 1 of 2026-12, batch 6: fp_time.i had __cmp__, which
# Python 3 doesn't call: == compared the objects and < raised a TypeError
def test_time_compared():
    early, same, late = (rf.Time.time_unix(t) for t in (10.0, 10.0, 20.0))
    assert early == same
    assert early != late
    assert not early != same  # noqa: SIM202 (the operator != is what is tested)
    assert early < late
    assert late > early
    assert early <= same
    assert late >= early
    assert not late <= early
    assert [t.unix_time for t in sorted([late, early])] == [10.0, 20.0]
    assert len({early, same, late}) == 2
    assert pickle.loads(pickle.dumps(early)) == early


def test_time_and_another_type():
    t = rf.Time.time_unix(10.0)
    assert t != 10.0
    with pytest.raises(TypeError):
        t < 10.0  # noqa: B015
