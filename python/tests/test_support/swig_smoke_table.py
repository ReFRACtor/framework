# The committed tables of python/tests/swig_smoke_test.py (plan FT3(d)).
#
# The list of classes comes from the .i files (swig_class_table.py). Every
# wrapped class that has a constructor in this build is either
#   * built by a no-argument constructor, or by a function in FACTORY here
#     (a function of a Ctx: c.any(rf.Pressure) gives an object of that type
#     taken from the serialized configuration fixtures), or
#   * found by exact type in the object graph of the configuration fixtures, or
#   * listed in EXCEPTION with the reason it is not smoke tested.
# swig_smoke_test.py checks that every class is in one of these.
import os
import re

import numpy as np

from refractor import framework as rf

_DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "test", "unit", "data")) + "/"
_INPUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "input")) + "/"
SID = "2014090915251774"


def d1(*v):
    return np.array(v, dtype=float)


def awu1(v, unit="dimensionless"):
    return rf.ArrayWithUnit_double_1(np.array(v, dtype=float), unit)


def aawu1(v, unit="dimensionless"):
    return rf.ArrayAdWithUnit_double_1(rf.ArrayAd_double_1(np.array(v, dtype=float)), unit)


def aawu2(v, unit="dimensionless"):
    return rf.ArrayAdWithUnit_double_2(rf.ArrayAd_double_2(np.array(v, dtype=float)), unit)


def static_input():
    return rf.HdfFile(_DATA + "lua/example_static_input.h5")


def ils_linear_table():
    return rf.IlsTableLinear(rf.HdfFile(_DATA + "in/ils/ils_linear_table.h5"), 0, "A-Band")


def met():
    return rf.ExampleMetFile(rf.HdfFile(_DATA + "in/common/met_example_data.h5"), SID)


def l1b():
    return rf.ExampleLevel1b(rf.HdfFile(_DATA + "in/common/l1b_example_data.h5"), SID)


def composite_initial_guess():
    v = rf.InitialGuessValue()
    v.apriori = d1(1.0, 2.0)
    v.apriori_covariance = np.eye(2)
    ig = rf.CompositeInitialGuess()
    ig.add_builder(v)
    return ig


def spectral_domain():
    return rf.SpectralDomain(np.linspace(12900.0, 13000.0, 11), rf.Unit("cm^-1"))


def spectrum():
    return rf.Spectrum(spectral_domain(), rf.SpectralRange(np.linspace(1.0, 2.0, 11), rf.Unit("W / cm^2 / sr / cm^-1")))


def disp():
    return rf.DispersionPolynomial(d1(12869.5614, 0.199492886), rf.Unit("cm^-1"), np.arange(1.0, 1806.0), "A-Band")


def sample_grid_domain():
    return rf.SampleGridSpectralDomain(spectral_domain(), "Test band")


def nlls_problem():
    return rf.NLLSMaxLikelihood(rf.MeyerMLProblem(d1(1.0, 2.0, 3.0), d1(1.0, 1.0, 1.0)))


def vec_array_ad_3():
    v = rf.vector_ArrayAd_double_3()
    v.push_back(rf.ArrayAd_double_3(np.ones((3, 2, 2))))
    return v


def rt_args(c):
    """(atmosphere, stokes_coefficient, sza, zen, azm) from the fixtures"""
    n = c.any(rf.RtAtmosphere).number_spectrometer
    return (c.any(rf.RtAtmosphere), c.any(rf.StokesCoefficient), np.full(n, 30.0), np.zeros(n), np.zeros(n))


# class name -> function of Ctx giving an instance
FACTORY = {
    "AbscoAer": lambda c: rf.AbscoAer(_DATA + "in/absco/aer/CO2_06200-06201_v0.0_init.nc"),
    "AbscoHdf": lambda c: rf.AbscoHdf(_DATA + "in/absco/legacy/h2o_hitran12.h5"),
    "AbsorberVmrLevel": lambda c: rf.AbsorberVmrLevel(c.any(rf.Pressure), np.full(c.any(rf.Pressure).number_level, 1e-6), "CO2"),
    "AbsorberVmrLevelScaled": lambda c: rf.AbsorberVmrLevelScaled(c.any(rf.Pressure), np.full(c.any(rf.Pressure).number_level, 1e-6), 1.0, "CO2"),
    "AbsorberVmrMet": lambda c: rf.AbsorberVmrMet(met(), c.any(rf.Pressure), 1.0, "H2O"),
    "AerosolExtinctionLevel": lambda c: rf.AerosolExtinctionLevel(c.any(rf.Pressure), np.full(c.any(rf.Pressure).number_level, 1e-3), "Kahn_2b"),
    "AerosolExtinctionLinear": lambda c: rf.AerosolExtinctionLinear(c.any(rf.Pressure), np.full(c.any(rf.Pressure).number_level, 1e-3), "Kahn_2b"),
    "AerosolExtinctionLog": lambda c: rf.AerosolExtinctionLog(c.any(rf.Pressure), np.full(c.any(rf.Pressure).number_level, 1e-3), "Kahn_2b"),
    "AerosolPhaseFunctionComputeHelper": lambda c: rf.AerosolPhaseFunctionComputeHelper(rf.DoubleWithUnit(13000.0, "cm^-1"), c.any(rf.Aerosol)),
    "AerosolPhaseFunctionPassThruHelper": lambda c: rf.AerosolPhaseFunctionPassThruHelper(vec_array_ad_3()),
    "AerosolPropertyHdf": lambda c: rf.AerosolPropertyHdf(rf.HdfFile(_DATA + "in/aerosol/l2_merra_aerosol.h5"), "strat/Properties", c.any(rf.Pressure)),
    "ApplyInstrumentUnits": lambda c: rf.ApplyInstrumentUnits(rf.Unit("W / cm^2 / sr / cm^-1"), 1.0),
    "BardMLProblem": lambda c: rf.BardMLProblem(d1(1.0, 2.0, 3.0), d1(1.0, 1.0, 1.0)),
    "MeyerMLProblem": lambda c: rf.MeyerMLProblem(d1(1.0, 2.0, 3.0), d1(1.0, 1.0, 1.0)),
    "NLLSMaxLikelihood": lambda c: nlls_problem(),
    "Cloud3dEffect": lambda c: rf.Cloud3dEffect(0.0, 1.0, "A-Band"),
    "CloudFractionFromState": lambda c: rf.CloudFractionFromState(0.1),
    "CompositeInitialGuess": lambda c: composite_initial_guess(),
    "ConnorConvergence": lambda c: rf.ConnorConvergence(c.any(rf.ForwardModel), 2.0, 7, 2, 1.4),
    "ConnorCostFunction": lambda c: rf.ConnorCostFunction(c.any(rf.StateVector), c.any(rf.ForwardModel), c.any(rf.Observation)),
    "ConnorErrorAnalysis": lambda c: rf.ConnorErrorAnalysis(c.build("ConnorSolver"), c.any(rf.ForwardModel), c.any(rf.Observation)),
    "ConnorSolver": lambda c: rf.ConnorSolver(c.build("ConnorCostFunction"), c.build("ConnorConvergence"), 10.0),
    "ConnorSolverState": lambda c: c.build("ConnorSolver").state,
    "ConnorIterationLog": lambda c: rf.ConnorIterationLog(c.any(rf.StateVector)),
    "SolverIterationLog": lambda c: rf.SolverIterationLog(c.any(rf.StateVector)),
    "DirectorExampleWeakPtr": lambda c: rf.DirectorExampleWeakPtr(rf.DirectorExample(5, "e1")),
    "ExampleLevel1bInfo": lambda c: rf.ExampleLevel1bInfo(_DATA + "in/common/l1b_example_data.h5"),
    "ExampleMetFile": lambda c: met(),
    "FirstOrderDriver": lambda c: rf.FirstOrderDriver(3, 1, 4, 4),
    "ForwardModelWithCloudHandling": lambda c: rf.ForwardModelWithCloudHandling(c.any(rf.ForwardModel), rf.CloudFractionFromState(0.1)),
    "GroundEmissivityPiecewise": lambda c: rf.GroundEmissivityPiecewise(awu1([5000.0, 6000.0], "cm^-1"), d1(0.9, 0.95)),
    "GroundLambertianPiecewise": lambda c: rf.GroundLambertianPiecewise(awu1([5000.0, 6000.0], "cm^-1"), d1(0.3, 0.4)),
    "GroundWithCloudHandling": lambda c: rf.GroundWithCloudHandling(c.any(rf.Ground), c.any(rf.Ground)),
    "IdentityIls": lambda c: rf.IdentityIls(sample_grid_domain()),
    "IdentitySpectrumSampling": lambda c: rf.IdentitySpectrumSampling(3),
    "IlsGaussian": lambda c: rf.IlsGaussian(1.0, "A-Band"),
    "IlsGrating": lambda c: rf.IlsGrating(disp(), ils_linear_table()),
    "IlsTableLinear": lambda c: ils_linear_table(),
    "IlsTableLog": lambda c: rf.IlsTableLog(rf.HdfFile(_DATA + "in/ils/ils_log_table.h5"), 0, "A-Band"),
    "InstrumentDoppler": lambda c: rf.InstrumentDoppler(rf.DoubleWithUnit(0.0, "m/s")),
    "Level1bCache": lambda c: rf.Level1bCache(l1b()),
    # Origin: F0 step 9a, bug 184: abstract in the wrapper until their .i
    # declared number_spectrometer
    "Level1bAverage": lambda c: rf.Level1bAverage([l1b(), l1b()]),
    "Level1bScaleRadiance": lambda c: rf.Level1bScaleRadiance(l1b(), d1(1.1, 0.9, 1.05)),
    "NamedSpectrum": lambda c: rf.NamedSpectrum(spectrum(), "name", 0),
    "PcloudDirect": lambda c: rf.PcloudDirect(awu1([500.0], "Pa")),
    "Poly1d": lambda c: rf.Poly1d(rf.ArrayAd_double_1(d1(1.0, 2.0, 3.0))),
    "PressureWithCloudHandling": lambda c: rf.PressureWithCloudHandling(c.any(rf.Pressure), 50000.0),
    "ScaleCloudDirect": lambda c: rf.ScaleCloudDirect(d1(1.0)),
    "SimpleFixedSpectrumSampling": lambda c: rf.SimpleFixedSpectrumSampling(1.0, 2.0, 0.1, 3.0, 4.0, 0.1, 5.0, 6.0, 0.1),
    "SolarAbsorptionGfitFile": lambda c: rf.SolarAbsorptionGfitFile(_INPUT + "common/input/solar/solar_merged.108", 1.0),
    "SolarContinuumPolynomial": lambda c: rf.SolarContinuumPolynomial(awu1([1.0, 0.1], "ph / (s * m^2 * micron)")),
    "SolarDopplerShiftDistanceVelocity": lambda c: rf.SolarDopplerShiftDistanceVelocity(rf.DoubleWithUnit(1.5e11, "m"), rf.DoubleWithUnit(100.0, "m/s")),
    "SpectralRange": lambda c: rf.SpectralRange(np.linspace(1.0, 2.0, 11), rf.Unit("W / cm^2 / sr / cm^-1")),
    "Spectrum": lambda c: spectrum(),
    "StateMappingAtIndexes": lambda c: rf.StateMappingAtIndexes(np.array([0, 2], dtype=np.int32)),
    "StateMappingBasisMatrix": lambda c: rf.StateMappingBasisMatrix(np.eye(2), np.eye(2)),
    "StateMappingComposite": lambda c: rf.StateMappingComposite([rf.StateMappingLinear(), rf.StateMappingLog()]),
    "StateMappingGaussian": lambda c: rf.StateMappingGaussian(c.any(rf.Pressure), True),
    "StateMappingOffset": lambda c: rf.StateMappingOffset(1.0, d1(1.0, 2.0)),
    "StateMappingScale": lambda c: rf.StateMappingScale(2.0, d1(1.0, 2.0)),
    "StringVectorToChar": lambda c: rf.StringVectorToChar(["a", "bc"]),
    "SurfaceTemperatureDirect": lambda c: rf.SurfaceTemperatureDirect(awu1([280.0], "K")),
    "TemperatureLevel": lambda c: rf.TemperatureLevel(np.full(c.any(rf.Pressure).number_level, 250.0), c.any(rf.Pressure)),
    "TemperatureLevelOffset": lambda c: rf.TemperatureLevelOffset(c.any(rf.Pressure), np.full(c.any(rf.Pressure).number_level, 250.0), 0.0),
    "TwostreamBrdfDriver": lambda c: rf.TwostreamBrdfDriver(1),
    "TwostreamRtDriver": lambda c: rf.TwostreamRtDriver(3, 1),
    "UniformSpectrumSampling": lambda c: rf.UniformSpectrumSampling(awu1([0.1], "cm^-1")),
    "VLidortBrdfDriver": lambda c: rf.VLidortBrdfDriver(4, 4),
    "XSecTableSimple": lambda c: rf.XSecTableSimple(awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0),
    "XSecTableTempDep": lambda c: rf.XSecTableTempDep(awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 3)), "cm^2"), 1.0),
}
FACTORY = {k: v for k, v in FACTORY.items() if v is not None}

def _tmp_file(name):
    import tempfile
    return os.path.join(tempfile.mkdtemp(prefix="swig_smoke_"), name)


def _ints(n, v=3):
    return (v,) * n


def _levels(c):
    return c.any(rf.Pressure).number_level


def _map_standard(c):
    sv = c.any(rf.StateVector)
    n = sv.observer_claimed_size
    mp = rf.MaxAPosterioriStandard([c.any(rf.ForwardModel)], [c.any(rf.Observation)], sv, np.zeros(n), np.eye(n))
    return mp


FACTORY2 = {
    "AbscoInterpolator": lambda c: rf.AbscoInterpolator(
        rf.AbscoAer(_DATA + "in/absco/aer/CO2_06200-06201_v0.0_init.nc"),
        awu1([50000.0, 80000.0], "Pa"), aawu1([250.0, 260.0], "K"), aawu2(np.zeros((1, 2)))),
    "AerosolPropertyRhHdf": lambda c: rf.AerosolPropertyRhHdf(
        rf.HdfFile(_DATA + "in/aerosol/l2_merra_aerosol_RH.h5"), "SS/Properties", c.any(rf.Pressure), c.any(rf.RelativeHumidity)),
    "AerosolShapeGaussian": lambda c: rf.AerosolShapeGaussian(c.any(rf.Pressure), d1(0.1, 0.5, 0.1), "Kahn_2b", True),
    "DispersionFit": lambda c: rf.DispersionFit(l1b()),
    "EmpiricalOrthogonalFunction": lambda c: rf.EmpiricalOrthogonalFunction(
        1.0, disp(), rf.HdfFile(_DATA + "in/eof/eof.h5"), 0, 0, 1, "A-Band"),
    "FdForwardModel": lambda c: rf.FdForwardModel(c.any(rf.ForwardModel), c.any(rf.StateVector), np.full(c.any(rf.StateVector).observer_claimed_size, 1e-3)),
    "FirstOrderRt": lambda c: rf.FirstOrderRt(*rt_args(c), 4, 4),
    "Fo_Dtwpgeometry_Master": lambda c: rf.Fo_Dtwpgeometry_Master(*_ints(8)),
    "Fo_Scalarss_Rtcalcs_I": lambda c: rf.Fo_Scalarss_Rtcalcs_I(*_ints(11)),
    "Fo_Scalarss_Rtcalcs_Ilps": lambda c: rf.Fo_Scalarss_Rtcalcs_Ilps(*_ints(16)),
    "Fo_Scalarss_Spherfuncs": lambda c: rf.Fo_Scalarss_Spherfuncs(*_ints(4)),
    "Fo_Sswpgeometry_Master": lambda c: rf.Fo_Sswpgeometry_Master(*_ints(14)),
    "Fo_Thermal_Rtcalcs_I": lambda c: rf.Fo_Thermal_Rtcalcs_I(*_ints(9)),
    "Fo_Thermal_Rtcalcs_Ilps": lambda c: rf.Fo_Thermal_Rtcalcs_Ilps(*_ints(12)),
    "GroundEmissivityPolynomial": lambda c: rf.GroundEmissivityPolynomial(
        np.array([[0.9, 0.0]]), awu1([5000.0], "cm^-1"), ["A-Band"]),
    "GroundRossLi": lambda c: rf.GroundRossLi(np.array([[0.3, 0.1, 0.1]]), awu1([13000.0], "cm^-1"), ["A-Band"]),
    "MaxAPosterioriStandard": lambda c: _map_standard(c),
    "NLLSProblemScaled": lambda c: rf.NLLSProblemScaled(d1(1.0, 1.0, 1.0), nlls_problem()),
    "NLLSSolverGSL": lambda c: rf.NLLSSolverGSL(nlls_problem(), 10),
    "NLLSSolverGSLLMDER": lambda c: rf.NLLSSolverGSLLMDER(nlls_problem(), 10),
    "NLLSSolverGSLLMSDER": lambda c: rf.NLLSSolverGSLLMSDER(nlls_problem(), 10),
    "NLLSSolverGSLSM": lambda c: rf.NLLSSolverGSLSM(nlls_problem(), 10),
    "NLLSSolverLM": lambda c: rf.NLLSSolverLM(nlls_problem(), 10),
    "NonuniformSpectrumSampling": lambda c: rf.NonuniformSpectrumSampling(
        spectral_domain(), spectral_domain(), spectral_domain(), rf.IdentitySpectrumSampling(3)),
    "OutputHdf": lambda c: rf.OutputHdf(_tmp_file("out.h5"), 3, 2, 1, 1),
    "PCAEigenSolverFortran": lambda c: rf.PCAEigenSolverFortran(np.random.default_rng(1).random((2, 3, 3)), 2),
    "RadianceScalingLinearFit": lambda c: rf.RadianceScalingLinearFit(
        rf.SpectralRange(np.linspace(1.0, 2.0, 11), rf.Unit("W / cm^2 / sr / cm^-1")), rf.DoubleWithUnit(13000.0, "cm^-1"), "A-Band"),
    "RadianceScalingSvFit": lambda c: rf.RadianceScalingSvFit(d1(1.0, 0.0), rf.DoubleWithUnit(13000.0, "cm^-1"), "A-Band"),
    "RadianceScalingSvMusesFit": lambda c: rf.RadianceScalingSvMusesFit(d1(1.0, 0.0), rf.DoubleWithUnit(13000.0, "cm^-1"), "A-Band"),
    "RayleighBodhaine": lambda c: rf.RayleighBodhaine(c.any(rf.Pressure), [c.any(rf.Altitude)], c.any(rf.Constant)),
    "SolarAbsorptionAndContinuum": lambda c: rf.SolarAbsorptionAndContinuum(
        rf.SolarDopplerShiftDistanceVelocity(rf.DoubleWithUnit(1.5e11, "m"), rf.DoubleWithUnit(100.0, "m/s")),
        rf.SolarAbsorptionTable(rf.HdfFile(_INPUT + "common/input/l2_solar_model.h5"), "Solar/Absorption/Absorption_1"),
        rf.SolarContinuumPolynomial(awu1([1.0, 0.1], "ph / (s * m^2 * micron)"))),
    "SolarAbsorptionTable": lambda c: rf.SolarAbsorptionTable(
        rf.HdfFile(_INPUT + "common/input/l2_solar_model.h5"), "Solar/Absorption/Absorption_1"),
    "SolarReferenceSpectrum": lambda c: rf.SolarReferenceSpectrum(spectrum()),
    "TwostreamRt": lambda c: rf.TwostreamRt(*rt_args(c)),
    "VlidortRt": lambda c: rf.VlidortRt(*rt_args(c), True, 4, 4, False),
    "VLidortRtDriver": lambda c: rf.VLidortRtDriver(4, 4, False, 1, d1(0.0), True),
    "Twostream_Ls_Brdf_Supplement": lambda c: rf.Twostream_Ls_Brdf_Supplement(*_ints(10)),
}
FACTORY.update(FACTORY2)

class _Logger:
    def __getattr__(self, name):
        return lambda *a, **k: None


def _abs_coeff(c):
    import pytest
    d = os.environ.get("abscodir", os.environ.get("ABSCODIR"))
    f = f"{d}/coeff/O3_19840-37879_v0.0_init_new.nc"
    if not d or not os.path.exists(f):
        pytest.skip("the ABSCO coefficient table is not in this installation")
    return rf.AbscoCoeff(f)


def _nlls_map_problem(c):
    return c.any(rf.NLLSMaxAPosteriori)


def _time(s="2006-09-14T12:27:22.000100Z"):
    return rf.Time.parse_time(s)


def _hdf_tmp():
    return rf.HdfFileGenerating(_tmp_file("generating.h5"))


def _optical_properties(cls, c):
    aer = c.any(rf.AerosolOptical)
    n = aer.number_particle
    # packed: layers x (gas, rayleigh, one column per aerosol) with the
    # jacobian as the third dimension
    nl = c.any(rf.Pressure).number_layer
    return cls(rf.ArrayAd_double_2(np.ones((nl, 2 + n)), np.zeros((nl, 2 + n, 2 + n))), 13000.0, aer, 1, n)


FACTORY3 = {
    "AbsorberXSec": lambda c: rf.AbsorberXSec(
        [c.build("AbsorberVmrLevel")], c.any(rf.Pressure), c.any(rf.Temperature), [c.any(rf.Altitude)],
        [rf.XSecTableSimple(awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)]),
    "DirectorExample": lambda c: rf.DirectorExample(5, "e1"),
    "NLLSMaxAPosteriori": lambda c: rf.NLLSMaxAPosteriori(c.build("MaxAPosterioriStandard")),
    "RamanSiorisEffect": lambda c: rf.RamanSiorisEffect(
        spectral_domain(), 1.0, 0, rf.DoubleWithUnit(30.0, "deg"), rf.DoubleWithUnit(10.0, "deg"), rf.DoubleWithUnit(20.0, "deg"),
        c.any(rf.AtmosphereStandard), c.build("SolarAbsorptionAndContinuum")),
    "FpException": lambda c: rf.FpException("message"),
    "AbscoCoeff": _abs_coeff,
    "ArrayWithUnit": lambda c: rf.ArrayWithUnit(np.array([1.0, 2.0]), "m"),
    "AtmosphereLegacy": lambda c: rf.AtmosphereLegacy(
        c.any(rf.Absorber), c.any(rf.Pressure), c.any(rf.Temperature), c.any(rf.Rayleigh), c.any(rf.Aerosol),
        c.any(rf.RelativeHumidity), c.any(rf.Ground), [c.any(rf.Altitude)], c.any(rf.Constant)),
    "BadSampleNoiseModel": lambda c: rf.BadSampleNoiseModel(c.any(rf.NoiseModel), np.zeros((2, 2), dtype=bool), 1.0),
    "ConnorSolverMAP": lambda c: rf.ConnorSolverMAP(rf.NLLSMaxAPosteriori(c.build("MaxAPosterioriStandard")), c.build("ConnorConvergence"), 10),
    "ErrorAnalysis": lambda c: rf.ErrorAnalysis(c.build("MaxAPosterioriStandard"), c.any(rf.ForwardModel), c.any(rf.Observation)),
    "IlsFastApply": lambda c: rf.IlsFastApply(
        np.ones((2, 2)), np.ones((8, 2)), np.zeros((8, 2)), np.array([0, 1], dtype=np.int32), sample_grid_domain(),
        rf.DoubleWithUnit(0.0, "cm^-1"), "A-Band"),
    "LRadRtFixedStokesCoefficient": lambda c: rf.LRadRtFixedStokesCoefficient(
        c.any(rf.RadiativeTransferFixedStokesCoefficient), c.any(rf.RtAtmosphere), 4, c.any(rf.SpectralBound), *rt_args(c)[2:], True),
    "PCARt": lambda c: rf.PCARt(c.any(rf.AtmosphereStandard), "O2", rf.PCABinning.UVVSWIR_V3, 5, 2, *rt_args(c)[1:], 4, 4),
    "PythonFpLogger": lambda c: rf.PythonFpLogger(_Logger()),
    "FmNLLSProblem": lambda c: rf.FmNLLSProblem(
        c.any(rf.ForwardModel), c.any(rf.StateVector), np.ones(3), np.ones(3),
        np.zeros(c.any(rf.StateVector).observer_claimed_size), np.eye(c.any(rf.StateVector).observer_claimed_size)),
    "GasVmrApriori": lambda c: rf.GasVmrApriori(
        met(), l1b(), c.any(rf.Altitude), rf.HdfFile(_DATA + "in/gas_vmr_apriori/reference_atmosphere.h5"), "/Reference_Atmosphere/", "CO2"),
    "HdfFileGenerating": lambda c: _hdf_tmp(),
    "LRadRtBase": lambda c: rf.LRadRtBase(c.any(rf.RtAtmosphere), c.any(rf.SpectralBound), *rt_args(c)[2:], True, 1),
    "Lidort_Brdf_Sup_Accessories": lambda c: rf.Lidort_Brdf_Sup_Accessories(rf.Brdf_Sup_Inputs(), c.exact("Lidort_Fixed_Inputs"), c.exact("Lidort_Modified_Inputs")),
    "MaxAPosterioriSqrtConstraint": lambda c: rf.MaxAPosterioriSqrtConstraint(
        [c.any(rf.ForwardModel)], [c.any(rf.Observation)], c.any(rf.StateVector),
        np.zeros(c.any(rf.StateVector).observer_claimed_size), np.eye(c.any(rf.StateVector).observer_claimed_size)),
    "MerraAerosol": lambda c: rf.MerraAerosol(
        rf.HdfFile(_DATA + "in/merra/MERRA_Composite_Selection_M02_O2A.hdf5"), rf.HdfFile(_DATA + "in/aerosol/l2_merra_aerosol.h5"),
        rf.DoubleWithUnit(36.278789520264, "deg"), rf.DoubleWithUnit(140.2403717041, "deg"), c.any(rf.Pressure),
        c.any(rf.RelativeHumidity), np.diag([3.24, 0.16, 1e-4])),
    "OpticalPropertiesLsi": lambda c: _optical_properties(rf.OpticalPropertiesLsi, c),
    "OpticalPropertiesPca": lambda c: _optical_properties(rf.OpticalPropertiesPca, c),
    "PCAEigenSolverGeneric": lambda c: rf.PCAEigenSolverGeneric([np.random.default_rng(1).random((3, 3)), np.random.default_rng(2).random((3, 3))], 2),
    "PressureHolder": lambda c: rf.PressureHolder(c.any(rf.Pressure)),
    "ReferenceVmrApriori": lambda c: rf.ReferenceVmrApriori(
        np.linspace(100000.0, 1000.0, 20), np.linspace(0.0, 30000.0, 20), np.linspace(290.0, 220.0, 20), np.linspace(0.0, 30000.0, 20),
        35.0, _time("2005-01-01T00:00:00"), 15.0, 45.945, _time("2004-07-21T20:41:11.484375")),
    "SampleGridSpectralDomain": lambda c: sample_grid_domain(),
    "SolarContinuumTable": lambda c: rf.SolarContinuumTable(rf.HdfFile(_INPUT + "common/input/l2_solar_model.h5"), "Solar/Continuum/Continuum_1"),
    "SolarDopplerShiftPolynomial": lambda c: rf.SolarDopplerShiftPolynomial(
        _time(), rf.DoubleWithUnit(77.18, "deg"), rf.DoubleWithUnit(74.12, "deg"), rf.DoubleWithUnit(167.49, "deg"), rf.DoubleWithUnit(416, "m")),
}
FACTORY.update(FACTORY3)

# class name -> reason it has no smoke test (construct, str, pickle, attributes)
_ABSTRACT_WITH_CONSTRUCTOR = (
    "abstract in C++ with a constructor that takes arguments: SWIG raises 'accessing abstract class' for every call, "
    "so it is only built by a Python subclass (FT3(e))")
EXCEPTION = {
    "BadSampleNoiseModel": "needs a NoiseModel to wrap and the only concrete NoiseModel in the wrapper is BadSampleNoiseModel itself",
    "SpectrallyResolvedNoise": "needs a NoiseModel to wrap and the only concrete NoiseModels in the wrapper are this and BadSampleNoiseModel, which need one too (wrapped in FT4 part 2, DR4; C++ test spectrally_resolved_noise_test.cc)",
    "CostMinimizerGSL": "needs a CostFunc, and none of the CostFunc classes is concrete in the wrapper",
    "IlsImpBase": _ABSTRACT_WITH_CONSTRUCTOR,
    "ObservationSvImpBase": _ABSTRACT_WITH_CONSTRUCTOR,
    "SampleGridImpBase": _ABSTRACT_WITH_CONSTRUCTOR,
    "XSecTableImpBase": _ABSTRACT_WITH_CONSTRUCTOR,
    "VLidort_Vbrdf_Sup_Accessories": "its arguments (VLidort_Fixed_Inputs, VLidort_Modified_Inputs) have no constructor in the wrapper",
}


# Attributes that are never read, (class name, attribute) -> reason
def _raises(reason, pairs):
    return {p: reason for p in pairs}


BAD_ATTRIBUTE = {}
BAD_ATTRIBUTE.update(_raises("raises until the model has been evaluated (no run in a smoke test)", [
    ("ModelMeasure", a) for a in [
        "model", "jacobian", "model_measure_diff", "model_measure_diff_jacobian",
        "uncert_weighted_model_measure_diff", "uncert_weighted_jacobian", "uncert_weighted_jac_inner_product"]]))
BAD_ATTRIBUTE.update(_raises("raises until the parameters have been set (the problem state's x has no size yet)", [
    ("BardNLLSProblem", "residual"), ("BardNLLSProblem", "jacobian"), ("NLLSProblem", "cost"),
    ("CostFuncDiff", "gradient"), ("ErrorAnalysis", "degrees_of_freedom"),
    ("FmNLLSProblem", "residual"), ("FmNLLSProblem", "jacobian"),
    ("MaxAPosterioriSqrtConstraint", "jacobian_fm"), ("MaxAPosterioriSqrtConstraint", "model_measure_diff_jacobian_fm"),
    ("MeyerNLLSProblem", "residual"), ("MeyerNLLSProblem", "jacobian"),
    ("NLLSMaxLikelihood", "residual"), ("NLLSMaxLikelihood", "jacobian"),
    ("NLLSMaxAPosteriori", "residual"), ("NLLSMaxAPosteriori", "jacobian"),
    ("NLLSProblemScaled", "residual"), ("NLLSProblemScaled", "jacobian")]))
BAD_ATTRIBUTE.update(_raises("raises until solve() has run (svd of an empty matrix)", [
    ("ConnorSolver", a) for a in ["aposteriori_covariance_scaled", "aposteriori_covariance", "x_solution_uncertainty", "averaging_kernel"]]))
BAD_ATTRIBUTE.update(_raises("raises until an initialize method has been called", [("OpticalProperties", "is_constant")]))
# bug 65: %python_attribute_derived defines no property
BAD_ATTRIBUTE.update(_raises("bug 65: %python_attribute_derived makes no property, AttributeError", [
    ("AbsorberAbsco", "number_spectrometer"), ("AbsorberAbsco", "number_layer")]))
# (declaring class, attribute) -> reason, attributes not read in the walk:
# they raise for an object whose parameters haven't been set (they aborted
# the process before, bug 59), and they run the forward model after.
# swig_smoke_test.py tests each before the first update.
UPDATE_FIRST_ATTRIBUTE = {
    (c, a): "needs the parameters set (bug 59)"
    for c, a in [
        ("MaxAPosteriori", "parameter_a_priori_diff"),
        ("MaxAPosteriori", "cov_weighted_parameter_a_priori_diff"),
        ("MaxAPosteriori", "weighted_model_measure_diff_aug"),
        ("MaxAPosteriori", "a_posteriori_covariance"),
        ("MaxAPosteriori", "averaging_kernel"),
        ("MaxAPosteriori", "param_a_posteriori_uncertainty"),
    ]
}


class Ctx:
    """What a factory gets: instances taken from the serialized
    configuration fixtures."""

    def __init__(self, instances):
        self.instances = instances  # list of objects, in the order found

    def any(self, cls):
        for o in self.instances:
            if isinstance(o, cls):
                return o
        raise LookupError(f"no {cls.__name__} in the configuration fixtures")

    def exact(self, name):
        for o in self.instances:
            if type(o).__name__ == name:
                return o
        return None


def walk_fixture_instances(classes, fixture_files):
    """Read each fixture and walk its object graph through the
    %python_attribute properties, returning every wrapped object found
    (each Python object once)."""
    found = []
    seen = set()

    def attrs_of(o):
        names = []
        for k in type(o).__mro__:
            e = classes.get(k.__name__, {})
            for a in e.get("attributes", ()):
                if (a not in names and a not in e["protected"]
                        and (k.__name__, a) not in UPDATE_FIRST_ATTRIBUTE):
                    names.append(a)
        return names

    def walk(o):
        if type(o).__name__ not in classes or id(o) in seen:
            return
        seen.add(id(o))
        found.append(o)
        for a in attrs_of(o):
            try:
                v = getattr(o, a)
            except Exception:
                continue
            if isinstance(v, (list, tuple)) or type(v).__name__.startswith("vector_"):
                try:
                    for x in v:
                        walk(x)
                except Exception:
                    pass
            else:
                walk(v)

    for f in fixture_files:
        m = rf.read_shelve(f)
        for k in m.keys():
            walk(m[k])
    return found


ABSTRACT_MESSAGES = (
    "No constructor defined",
    "accessing abstract class or protected constructor",
)


class NeedsFactory(Exception):
    """Raised by Ctx.build for a class that has a constructor with arguments
    but no entry in FACTORY"""


class NotConstructible(Exception):
    """Raised by Ctx.build for a class that is abstract"""


def documents_constructor_with_arguments(cls, name):
    """Whether the docstring of `cls` has a constructor with arguments. The
    copy constructor doesn't count: an abstract class may have one."""
    doc = (cls.__init__.__doc__ or "").replace("\n", " ")
    copy = rf"(?:const\s+)?(?:\w+::)*{name}\s*(?:const\s*)?&+\s*\w*\s*\)"
    return re.search(rf"::{name}\(\s*(?!{copy})[^)\s]", doc) is not None


def _build(self, name):
    """Instance of the wrapped class `name`: from FACTORY, else by exact type
    from the fixtures, else by calling the class without arguments. Raises
    NotConstructible for an abstract class."""
    if name in FACTORY:
        return FACTORY[name](self)
    cls = getattr(rf, name)
    o = self.exact(name)
    if o is not None:
        return o
    try:
        return cls()
    except (RuntimeError, AttributeError) as e:
        if str(e).startswith(ABSTRACT_MESSAGES):
            # Without arguments SWIG also says "abstract" for a class that has
            # a constructor with arguments: the docstring has its signatures.
            if documents_constructor_with_arguments(cls, name):
                raise NeedsFactory(name) from e
            raise NotConstructible(name) from e
        raise


Ctx.build = _build


# Classes that can't be constructed from Python but whose instances the
# fixtures hold, reached as wrapped objects of exactly this type (SWIG hands
# out the LIDORT and Spurr interface members by their declared type). The
# smoke test decides at collection which classes are abstract, and loading
# the fixtures for that took 4.6 GB in every pytest process (a pytest-xdist
# worker included) for the whole session, so it reads this table instead.
# Kept honest at run time: test_construct fails for a name here that the
# fixtures no longer hold, test_abstract_classes for one missing here.
FIXTURE_ONLY = {
    "Lidort_Fixed_Inputs", "Lidort_Fixed_Lininputs", "Lidort_Linoutputs",
    "Lidort_Linsup_Inout", "Lidort_Modified_Inputs", "Lidort_Modified_Lininputs",
    "Lidort_Outputs", "Lidort_Sup_Inout",
    "Spurr_Brdf_Input_Exception_Handling_Base", "Spurr_Brdf_Lin_Sup_Inputs_Base",
    "Spurr_Brdf_Lin_Sup_Masters_Base", "Spurr_Brdf_Lin_Sup_Outputs_Base",
    "Spurr_Brdf_Output_Exception_Handling_Base", "Spurr_Brdf_Sup_Inputs_Base",
    "Spurr_Brdf_Sup_Outputs_Base", "Spurr_Fixed_Inputs_Base",
    "Spurr_Fixed_Lininputs_Base", "Spurr_Lin_Sup_Inout_Base", "Spurr_Linoutputs_Base",
    "Spurr_Lps_Masters_Base", "Spurr_Modified_Inputs_Base",
    "Spurr_Modified_Lininputs_Base", "Spurr_Outputs_Base", "Spurr_Sup_Inout_Base",
}

_SHARED_CTX = []


def release_shared_ctx():
    """Drop the shared Ctx (about 4.6 GB: the eight configuration fixtures,
    mostly their LinearInterpolate tables) and give the memory back to the
    system; glibc keeps freed small blocks otherwise. For the end of a
    module that used it."""
    import ctypes
    import gc

    _SHARED_CTX.clear()
    gc.collect()
    try:
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except (OSError, AttributeError):
        pass


def shared_ctx():
    """The Ctx over the instances in all of the configuration fixtures, made
    once per process (it takes about ten seconds); release_shared_ctx drops it"""
    import glob

    from test_support import sample_data, swig_class_table

    if not _SHARED_CTX:
        files = sorted(glob.glob(sample_data.serialized_test_data_dir + "*.bin.gz"))
        _SHARED_CTX.append(Ctx(walk_fixture_instances(swig_class_table.swig_classes(), files)))
    return _SHARED_CTX[0]
