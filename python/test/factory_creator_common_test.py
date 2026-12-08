from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_default_constants():
    c = build(creator.common.DefaultConstants)
    assert isinstance(c, rf.DefaultConstant)
    assert isinstance(c, rf.Constant)
    assert c.avogadro_constant.value == approx(6.02214e23, rel=1e-4)
