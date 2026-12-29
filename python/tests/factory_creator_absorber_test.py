from test_support import *
from test_support.creator_support import *

ref_atm_file = os.path.join(unit_test_dir, "lua/example_static_input.h5")
legacy_h2o = "{absco_base_path}/legacy/h2o_hitran12.h5"

pytestmark = pytest.mark.skipif(absco_data_dir is None,
                                reason="need the abscodir ABSCO tables")


def absco_cfg(lam, **kw):
    # build() takes the common store as "store": the filename template
    # is formatted with it
    cfg = dict(store={"absco_base_path": absco_data_dir}, filename=legacy_h2o,
               spec_win=lam["spec_win"], instrument=lam["instrument"])
    cfg.update(kw)
    return cfg


def vmr_level(lam, gas="O2", **kw):
    n = lam["pressure"].max_number_level
    cfg = dict(vmr_profile=np.full(n, 0.21), pressure=lam["pressure"])
    cfg.update(kw)
    return build(creator.absorber.AbsorberVmrLevel,
                 create_args={"gas_name": gas}, **cfg)


# Origin: plan FT5 (A15)
def test_gas_vmr_apriori_met_l1b(lam):
    v = build(creator.absorber.GasVmrAprioriMetL1b, l1b=lam["l1b"],
              met=lam["met"], pressure=lam["pressure"],
              altitude=lam["altitude"], reference_atm_file=ref_atm_file,
              create_args={"gas_name": "CO2"})
    assert v.shape == (lam["pressure"].max_number_level,)
    assert np.all(v > 300e-6) and np.all(v < 500e-6)


# Origin: plan FT5 (A16): the gas name comes from the caller or the config;
# a reference atmosphere file that is not there is an error
def test_gas_vmr_apriori_met_l1b_errors(lam):
    cfg = dict(l1b=lam["l1b"], met=lam["met"], pressure=lam["pressure"],
               altitude=lam["altitude"], reference_atm_file=ref_atm_file)
    with pytest.raises(param.ParamError, match="gas_name"):
        build(creator.absorber.GasVmrAprioriMetL1b, **cfg)
    v = build(creator.absorber.GasVmrAprioriMetL1b, gas_name="CO2", **cfg)
    assert v.shape[0] == lam["pressure"].max_number_level
    cfg["reference_atm_file"] = "/no/such/file.h5"
    with pytest.raises(param.ParamError, match="reference atmosphere"):
        build(creator.absorber.GasVmrAprioriMetL1b, gas_name="CO2", **cfg)


# Origin: plan FT5 (A15): the TCCON style a priori from the scenario
def test_gas_vmr_apriori(lam):
    v = build(creator.absorber.GasVmrApriori, pressure=lam["pressure"],
              temperature=lam["temperature"], latitude=lam["latitude"],
              time=lam["time"], altitude=lam["altitude"],
              reference_atm_file=ref_atm_file,
              create_args={"gas_name": "CO2"})
    assert v.shape == (lam["pressure"].max_number_level,)
    assert np.all(v > 300e-6) and np.all(v < 500e-6)


# Origin: plan FT5 (A15)
def test_absorber_vmr_level(lam):
    v = vmr_level(lam)
    assert isinstance(v, rf.AbsorberVmrLevel)
    assert v.gas_name == "O2"
    assert isinstance(v.state_mapping, rf.StateMappingLinear)


# Origin: plan FT5 (A15, A16)
def test_absorber_vmr_level_mapping_options(lam):
    assert isinstance(vmr_level(lam, log_retrieval=True).state_mapping,
                      rf.StateMappingLog)
    assert isinstance(vmr_level(lam, log_retrieval=False).state_mapping,
                      rf.StateMappingLinear)
    assert isinstance(vmr_level(lam, mapping=rf.StateMappingLog()
                                ).state_mapping, rf.StateMappingLog)
    with pytest.raises(param.ParamError, match="ambiguous"):
        vmr_level(lam, log_retrieval=True, mapping=rf.StateMappingLog())


# Origin: plan FT5 (A16): the gas name, NaN and negative values for a log
# retrieval are errors
def test_absorber_vmr_level_errors(lam):
    n = lam["pressure"].max_number_level
    cfg = dict(vmr_profile=np.full(n, 0.21), pressure=lam["pressure"])
    with pytest.raises(param.ParamError, match="gas_name"):
        build(creator.absorber.AbsorberVmrLevel, **cfg)
    # gas_name as a parameter works
    v = build(creator.absorber.AbsorberVmrLevel, gas_name="O2", **cfg)
    assert v.gas_name == "O2"
    bad = np.full(n, 0.21)
    bad[3] = np.nan
    with pytest.raises(param.ParamError, match="NaN"):
        vmr_level(lam, vmr_profile=bad)
    bad[3] = -1.0
    with pytest.raises(param.ParamError, match="negative"):
        vmr_level(lam, vmr_profile=bad, log_retrieval=True)
    # a negative value is fine in a linear retrieval
    vmr_level(lam, vmr_profile=bad)


# Origin: plan FT5 (A15)
def test_absorber_vmr_level_coeff_pressure(lam):
    n = lam["pressure"].max_number_level
    coeff_p = rf.PressureSigma(np.array([0.0, 0.0, 0.0]),
                               np.array([0.3, 0.6, 1.0]), 1000.0)
    v = vmr_level(lam, vmr_profile=np.full(3, 0.21), coeff_pressure=coeff_p,
                  mapping=rf.StateMappingLinear())
    assert isinstance(v, rf.AbsorberVmrLevel)
    assert v.sub_state_vector_values.value.shape == (3,)


# Origin: plan FT5 (A15)
def test_absorber_vmr_level_scaled(lam):
    n = lam["pressure"].max_number_level
    v = build(creator.absorber.AbsorberVmrLevelScaled,
              vmr_profile=np.full(n, 0.21), pressure=lam["pressure"],
              scaling=1.1, create_args={"gas_name": "O2"})
    assert isinstance(v, rf.AbsorberVmrLevelScaled)
    assert v.gas_name == "O2"
    # The scaling is the (one element) state
    assert v.sub_state_vector_values.value == approx([1.1])
    # The default scaling is 1
    v = build(creator.absorber.AbsorberVmrLevelScaled,
              vmr_profile=np.full(n, 0.21), pressure=lam["pressure"],
              create_args={"gas_name": "O2"})
    assert v.sub_state_vector_values.value == approx([1.0])
    with pytest.raises(param.ParamError, match="gas_name"):
        build(creator.absorber.AbsorberVmrLevelScaled,
              vmr_profile=np.full(n, 0.21), pressure=lam["pressure"])
    with pytest.raises(param.ParamError, match="NaN"):
        build(creator.absorber.AbsorberVmrLevelScaled,
              vmr_profile=np.full(n, np.nan), pressure=lam["pressure"],
              gas_name="O2")


# Origin: plan FT5 (A15)
def test_absorber_vmr_met(lam):
    v = build(creator.absorber.AbsorberVmrMet, met=lam["met"],
              pressure=lam["pressure"], vmr_profile=np.array([1.0]),
              create_args={"gas_name": "H2O"})
    assert isinstance(v, rf.AbsorberVmrMet)
    assert v.gas_name == "H2O"
    with pytest.raises(param.ParamError, match="gas_name"):
        build(creator.absorber.AbsorberVmrMet, met=lam["met"],
              pressure=lam["pressure"], vmr_profile=np.array([1.0]))


# Origin: plan FT5 (A15)
def test_abscocreator_legacy(lam):
    a = build(creator.absorber.AbscoLegacy, **absco_cfg(lam))
    assert isinstance(a, rf.AbscoHdf)
    assert isinstance(a, rf.GasAbsorption)


# Origin: plan FT5 (A15): the filename is a template with the gas name
def test_abscocreator_legacy_filename_template(lam):
    a = build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path}/legacy/{gas!l}_hitran12.h5"),
              create_args={"gas_name": "H2O"})
    assert isinstance(a, rf.AbscoHdf)
    # A file that is not there is first looked for as a glob
    with pytest.raises(param.ParamError, match="No ABSCO filename"):
        build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path}/legacy/{gas!l}_nothing.h5"),
              create_args={"gas_name": "H2O"})


# Origin: plan FT5 (A15, A16)
def test_abscocreator_filename_errors(lam):
    with pytest.raises(param.ParamError, match="No ABSCO filename"):
        build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="/no/such/absco.h5"))
    with pytest.raises(param.ParamError, match="formatting"):
        build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path"))
    # More than one file matches the glob
    with pytest.raises(param.ParamError, match="multiple"):
        build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path}/legacy/*"))
    with pytest.raises(param.ParamError, match="No ABSCO"):
        build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path}/legacy/h2o_zz*"))


# Origin: plan FT5 (A15). F0 step 9, bug 41: absorber.py AbscoCreator.create
# set "check_filenmae" (misspelled) after a glob found exactly one file,
# so check_filename still named the pattern and the creator then raised
# "HDF ABSCO filename does not exist" for a glob that matched.
def test_abscocreator_filename_glob(lam):
    a = build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path}/legacy/h2o_hitran1?.h5"))
    assert isinstance(a, rf.AbscoHdf)
    assert os.path.basename(a.file_name) == "h2o_hitran12.h5"


# Origin: plan FT5 (A15, A16): the interpolation method and the table scale
def test_abscocreator_options(lam):
    for method in (0, 1, creator.absorber.AbscoInterpolationOption.nearest_neighbor):
        a = build(creator.absorber.AbscoLegacy,
                  **absco_cfg(lam, interp_method=method, cache_size=100))
        assert isinstance(a, rf.AbscoHdf)
    # The legacy format has no wavenumber interpolation, the AER one has
    with pytest.raises(param.ParamError, match="interpolation"):
        build(creator.absorber.AbscoLegacy, **absco_cfg(lam, interp_method=2))
    with pytest.raises(param.ParamError):
        build(creator.absorber.AbscoLegacy, **absco_cfg(lam, interp_method=-1))
    with pytest.raises(param.ParamError):
        build(creator.absorber.AbscoLegacy, **absco_cfg(lam, cache_size=1.5))


# Origin: plan FT5 (A15): a table scale per spectral channel extends the
# bound by the instrument's high resolution extension
def test_abscocreator_table_scale_per_channel(lam):
    a = build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, table_scale=[1.0, 1.0, 1.004]))
    assert isinstance(a, rf.AbscoHdf)
    with pytest.raises(param.ParamError):
        build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, table_scale=5))


# Origin: plan FT5 (A15). F0 step 9, bug 42: absorber.py
# AbscoCreator.absco_object (the base class's, which should raise
# NotImplementedError) took only (absco_filename, table_scale), but create()
# calls it with cache_size and interp_method (and a spectral bound for a
# table scale per channel), so the base class raised a TypeError instead.
def test_absco_creator_base_is_abstract(lam):
    with pytest.raises(NotImplementedError, match="inherited creator"):
        build(creator.absorber.AbscoCreator, **absco_cfg(lam))
    with pytest.raises(NotImplementedError, match="inherited creator"):
        build(creator.absorber.AbscoCreator,
              **absco_cfg(lam, table_scale=[1.0, 1.0, 1.004]))


# Origin: plan FT5 (A15)
def test_absco_aer(lam):
    fname = "{absco_base_path}/aer/H2O_06200-06201_v0.0_init.nc"
    if not os.path.exists(fname.format(absco_base_path=absco_data_dir)):
        pytest.skip("need the AER ABSCO test table")
    a = build(creator.absorber.AbscoAer, **absco_cfg(lam, filename=fname))
    assert isinstance(a, rf.AbscoAer)
    # AER tables also interpolate in wavenumber
    a = build(creator.absorber.AbscoAer, **absco_cfg(
        lam, filename=fname, interp_method=creator.absorber.AbscoInterpolationOption.interpolate))
    assert isinstance(a, rf.AbscoAer)
    with pytest.raises(param.ParamError, match="interpolation"):
        build(creator.absorber.AbscoAer, **absco_cfg(
            lam, filename=fname, interp_method=3))


# Origin: plan FT5 (A15)
def test_cross_section_table_ascii(tmp_path):
    # 3 columns: the spectral grid and a simple table
    simple = tmp_path / "simple.dat"
    np.savetxt(simple, np.column_stack([np.linspace(300, 310, 5),
                                        np.linspace(1, 2, 5)]))
    x = build(creator.absorber.CrossSectionTableAscii, filename=str(simple))
    assert isinstance(x, rf.XSecTableSimple)
    # four or more columns are temperature dependent
    dep = tmp_path / "dep.dat"
    np.savetxt(dep, np.column_stack([np.linspace(300, 310, 5),
                                     np.linspace(1, 2, 5),
                                     np.linspace(1, 2, 5) * 1e-3,
                                     np.linspace(1, 2, 5) * 1e-5]))
    x = build(creator.absorber.CrossSectionTableAscii, filename=str(dep),
              conversion_factor=1e20, spectral_unit="nm",
              cross_section_unit="cm^2")
    assert isinstance(x, rf.XSecTableTempDep)
    assert isinstance(x, rf.XSecTable)


# Origin: plan FT5 (A15)
def test_absorber_gas_definition(lam):
    vmr = vmr_level(lam)
    absco = build(creator.absorber.AbscoLegacy, **absco_cfg(lam))
    d = build(creator.absorber.AbsorberGasDefinition, vmr=vmr,
              absorption=absco)
    assert d["vmr"] is vmr
    assert d["absorption"] is absco
    with pytest.raises(param.ParamError):
        build(creator.absorber.AbsorberGasDefinition, vmr=vmr,
              absorption="not an absorption")


# Origin: plan FT5 (A15): AbsorberBase's gas definitions; a gas with no
# block of its own uses the default definition, or it is an error
def test_absorber_base_gas_definitions(lam):
    c = make(creator.absorber.AbsorberBase, gases=["A", "B"],
             A={"x": 1}, default_gas_definition=lambda gas_name: {"d": gas_name})
    defs = list(c.gas_definitions())
    assert defs == [{"x": 1}, {"d": "B"}]
    c = make(creator.absorber.AbsorberBase, gases=["A"])
    with pytest.raises(param.ParamError, match="No definition"):
        list(c.gas_definitions())


# Origin: plan FT5 (A15)
def test_absorber_vmr_only(lam):
    vmr = vmr_level(lam)
    v = build(creator.absorber.AbsorberVmrOnly, gases=["O2"],
              O2={"vmr": vmr})
    assert v == [vmr]
    with pytest.raises(param.ParamError, match="vmr"):
        build(creator.absorber.AbsorberVmrOnly, gases=["O2"], O2={})


# Origin: plan FT5 (A15)
def test_absorber_absco(lam):
    vmr = vmr_level(lam)
    absco = build(creator.absorber.AbscoLegacy, **absco_cfg(lam))
    cfg = dict(gases=["O2"], pressure=lam["pressure"],
               temperature=lam["temperature"], altitude=lam["altitude"],
               constants=lam["constants"],
               O2={"vmr": vmr, "absorption": absco})
    a = build(creator.absorber.AbsorberAbsco, **cfg)
    assert isinstance(a, rf.AbsorberAbsco)
    assert a.number_species == 1
    assert a.gas_name(0) == "O2"
    # the number of sub layers is optional
    a = build(creator.absorber.AbsorberAbsco, num_sub_layers=2, **cfg)
    assert isinstance(a, rf.AbsorberAbsco)


# Origin: plan FT5 (A16)
def test_absorber_absco_incomplete_gas_definition(lam):
    vmr = vmr_level(lam)
    cfg = dict(gases=["O2"], pressure=lam["pressure"],
               temperature=lam["temperature"], altitude=lam["altitude"],
               constants=lam["constants"])
    with pytest.raises(param.ParamError, match="vmr"):
        build(creator.absorber.AbsorberAbsco, O2={"absorption": 1}, **cfg)
    with pytest.raises(param.ParamError, match="absorption"):
        build(creator.absorber.AbsorberAbsco, O2={"vmr": vmr}, **cfg)


# Origin: plan FT5 (A15)
def test_absorber_xsec(lam, tmp_path):
    simple = tmp_path / "simple.dat"
    np.savetxt(simple, np.column_stack([np.linspace(300, 310, 5),
                                        np.linspace(1, 2, 5)]))
    xs = build(creator.absorber.CrossSectionTableAscii, filename=str(simple))
    vmr = vmr_level(lam, gas="SO2")
    d = build(creator.absorber.CrossSectionGasDefinition, vmr=vmr,
              cross_section=xs)
    assert d["cross_section"] is xs
    a = build(creator.absorber.AbsorberXSec, gases=["SO2"],
              pressure=lam["pressure"], temperature=lam["temperature"],
              altitude=lam["altitude"], SO2=d)
    assert isinstance(a, rf.AbsorberXSec)
    with pytest.raises(param.ParamError, match="cross_section"):
        build(creator.absorber.AbsorberXSec, gases=["SO2"],
              pressure=lam["pressure"], temperature=lam["temperature"],
              altitude=lam["altitude"], SO2={"vmr": vmr})
    with pytest.raises(param.ParamError, match="vmr"):
        build(creator.absorber.AbsorberXSec, gases=["SO2"],
              pressure=lam["pressure"], temperature=lam["temperature"],
              altitude=lam["altitude"], SO2={})


# Origin: review pass 1 of 2026-12, P23: a file of one line or one column was
# an IndexError
def test_cross_section_table_ascii_columns(tmp_path):
    def table(array):
        fname = tmp_path / "table.dat"
        np.savetxt(fname, array)
        return build(creator.absorber.CrossSectionTableAscii, filename=str(fname))
    with pytest.raises(param.ParamError, match="no data column"):
        table(np.ones((5, 1)))
    with pytest.raises(param.ParamError, match="has 1 spectral points"):
        table(np.array([[300.0, 1.0]]))


# Origin: review pass 1 of 2026-12, P23: an unknown name in the template was a
# bare KeyError, and a "gas" in the common store a TypeError
def test_abscocreator_filename_template_names(lam):
    with pytest.raises(param.ParamError, match="uses the name 'foo'"):
        build(creator.absorber.AbscoLegacy, **absco_cfg(lam, filename="{foo}/h2o.h5"))
    cfg = absco_cfg(lam, filename="{absco_base_path}/legacy/{gas!l}_hitran12.h5")
    cfg["store"] = {**cfg.get("store", {}), "gas": "O2"}
    a = build(creator.absorber.AbscoLegacy, create_args={"gas_name": "H2O"}, **cfg)
    assert os.path.basename(a.file_name) == "h2o_hitran12.h5"
