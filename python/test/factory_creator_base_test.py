from test_support import *
from test_support.creator_support import *
from refractor.framework.factory import process_config


class Sum(creator.Creator):
    x = param.Scalar()
    y = param.Scalar(default=10)

    def create(self, **kwargs):
        return self.x() + self.y()


# Origin: plan FT5 (A16). F0 step 9, bug 51: base.py
# Creator.register_parameter built its error message with "attr_name",
# which is not defined there (it is param_name), so registering a reserved
# name raised NameError instead of the ParamError.
def test_register_reserved_parameter_name():
    with pytest.raises(param.ParamError, match="'create' as a parameter name in the Sum"):
        Sum({}).register_parameter("create", param.Scalar())
