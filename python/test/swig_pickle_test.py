from test_support import *
import pickle

def test_psigma_pickle():
    '''Test pickling of PressureSigma class.'''
    psigma = rf.PressureSigma([0,0,0],[0.3,0.6,1.0], 10)
    t = pickle.dumps(psigma)
    psigma2 = pickle.loads(t)
    assert psigma.a == approx(psigma2.a)
    assert psigma.b == approx(psigma2.b)


def round_trip(obj):
    return pickle.loads(pickle.dumps(obj))


# Origin: bug 60: Time.__reduce__ called self.pgs(), which doesn't exist
def test_time_pickle():
    t = rf.Time.time_pgs(1.5e8)
    assert round_trip(t).pgs_time == t.pgs_time


# Origin: bug 62: SolarDopplerShiftDistanceVelocity wasn't registered for
# serialization
def test_solar_doppler_shift_distance_velocity_pickle():
    s = rf.SolarDopplerShiftDistanceVelocity(rf.DoubleWithUnit(1.5e11, "m"),
                                             rf.DoubleWithUnit(100.0, "m/s"))
    s2 = round_trip(s)
    assert s2.solar_distance.value == s.solar_distance.value
    sd = rf.SpectralDomain(np.array([13000.0, 13001.0]), rf.Unit("cm^-1"))
    assert s2.doppler_stretch(sd).data == approx(s.doppler_stretch(sd).data, rel=1e-14)


# Origin: bug 61: FdForwardModel's serialize() was declared and never defined
def test_fd_forward_model_pickle(lambertian_objects):
    sv = lambertian_objects.state_vector
    fd = rf.FdForwardModel(lambertian_objects.forward_model, sv, np.full(sv.observer_claimed_size, 1e-3))
    fd2 = round_trip(fd)
    assert fd2.num_channels == fd.num_channels
    assert list(fd2.state_vector.state) == list(sv.state)
    assert list(fd2.spectral_domain(0).data) == list(fd.spectral_domain(0).data)


# Origin: bug 64: in Python FmNLLSProblem wasn't an NLLSProblem, nor a
# GenericObject, so it couldn't be pickled
def test_fm_nlls_problem_pickle(lambertian_objects):
    sv = lambertian_objects.state_vector
    n = sv.observer_claimed_size
    p = rf.FmNLLSProblem(lambertian_objects.forward_model, sv, np.ones(3), np.ones(3), np.zeros(n), np.eye(n))
    assert isinstance(p, rf.NLLSProblem)
    p2 = round_trip(p)
    assert p2.parameter_size == p.parameter_size
    assert p2.residual_size == p.residual_size
