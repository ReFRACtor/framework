import numpy as np
import pytest
import refractor.framework as rf


class TwoElements(rf.GenericStateImpBase):
    """Gives the state vector its size"""

    def __init__(self):
        super().__init__()
        self.init(np.zeros(2), rf.StateMappingLinear())

    def state_vector_name_i(self, i):
        return f"x{i}"


class LinearForwardModel(rf.ForwardModel):
    """radiance = matrix @ state vector, one channel"""

    matrix = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, -1.0], [2.0, 1.0]])
    grid = rf.SpectralDomain(np.linspace(12900.0, 13000.0, 5), rf.Unit("cm^-1"))

    def __init__(self, state_vector):
        super().__init__()
        self.state_vector = state_vector

    def _v_num_channels(self):
        return 1

    def spectral_domain(self, i):
        return self.grid

    def setup_grid(self):
        pass

    def radiance(self, i, skip_jacobian=False):
        value = self.matrix @ self.state_vector.state
        data = value if skip_jacobian else rf.ArrayAd_double_1(value, self.matrix)
        return rf.Spectrum(self.grid, rf.SpectralRange(data, rf.Unit("W")))


class ConstantObservation(rf.Observation):
    def _v_num_channels(self):
        return 1

    def spectral_domain(self, i):
        return LinearForwardModel.grid

    def radiance(self, i, skip_jacobian=False):
        return rf.Spectrum(LinearForwardModel.grid, rf.SpectralRange(np.ones(5), rf.Unit("W"), np.full(5, 0.5)))


# Origin: review pass 1 of 2026-12, batch 6: averaging_kernel was not in the wrapper
def test_averaging_kernel():
    sv = rf.StateVector()
    state = TwoElements()
    sv.add_observer(state)
    sv.update_state(np.zeros(2))
    fm = LinearForwardModel(sv)
    covariance = np.array([[1.0, 0.3], [0.3, 2.0]])
    problem = rf.MaxAPosterioriStandard([fm], [ConstantObservation()], sv, np.zeros(2), covariance)
    problem.parameters = np.array([0.5, 0.25])

    information = fm.matrix.T @ fm.matrix / 0.5**2
    expected = np.linalg.inv(information + np.linalg.inv(covariance)) @ information
    assert problem.averaging_kernel == pytest.approx(expected)
    # The same from what is left of the a priori
    assert problem.averaging_kernel == pytest.approx(
        np.eye(2) - problem.a_posteriori_covariance @ np.linalg.inv(covariance))
