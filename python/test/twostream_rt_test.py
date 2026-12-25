# Bad input to TwostreamRt and TwostreamRtDriver.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


pars = rf.Lidort_Pars.instance()


# Origin: plan FT7, bug 98: TwostreamRtDriver didn't check the number
# of layers against what 2stream was built for (Lidort_Pars.maxlayers(), 70
# here): 71, 500, 0 and -3 were taken, and with more than the maximum the
# first use, setup_height_grid, hit Blitz's slice assertion (SIGABRT in
# Debug, a write past the array in Release). Changed F0 step 9 (fixed): a
# strict xfail and a subprocess crash test before.
@pytest.mark.parametrize("nlayers", [pars.maxlayers() + 1, 500, 0, -3])
def test_layers_out_of_range_refused(nlayers):
    with pytest.raises(RuntimeError, match=f"number of layers {nlayers} is outside 1 to {pars.maxlayers()}"):
        rf.TwostreamRtDriver(nlayers, 1)
    rf.TwostreamRtDriver(pars.maxlayers(), 1)
