from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15). F0 step 9, bug 40: l1b.py ValueFromLevel1b.create
# did "return param.ParamError(...)" for a field that does not exist,
# so the caller got an exception object as the value instead of an
# error.
def test_value_from_level1b_missing_field(lam):
    with pytest.raises(param.ParamError, match="no_such_field"):
        build(creator.l1b.ValueFromLevel1b, l1b=lam["l1b"],
              field="no_such_field")
