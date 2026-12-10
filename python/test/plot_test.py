import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import refractor.framework as rf  # noqa: E402


# Origin: F0 step 9a, a new bug row (batch 1's ruff F821): with
# show_residual=True plot_microwindows divided by `uncert`, which isn't
# defined (NameError); it is the measurement uncertainty.
def test_plot_microwindows_residual():
    grid = np.array([1.0, 2.0, 3.0, 10.0, 11.0])
    meas = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    mod = meas + 0.5
    uncert = np.full(5, 0.25)
    plt.close("all")
    try:
        rf.plot_microwindows(grid, meas, grid, mod, meas_uncert=uncert, show_residual=True)
        # one figure per microwindow, then residual, SNR and uncertainty
        assert len(plt.get_fignums()) == 5
        line = plt.figure(plt.get_fignums()[0]).axes[0].lines[0]
        assert line.get_ydata() == pytest.approx([2.0, 2.0, 2.0])
    finally:
        plt.close("all")
