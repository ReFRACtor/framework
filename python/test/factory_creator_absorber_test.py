from test_support import *
from test_support.creator_support import *


legacy_h2o = "{absco_base_path}/legacy/h2o_hitran12.h5"


def absco_cfg(lam, **kw):
    # build() takes the common store as "store": the filename template
    # is formatted with it
    cfg = dict(store={"absco_base_path": absco_data_dir}, filename=legacy_h2o,
               spec_win=lam["spec_win"], instrument=lam["instrument"])
    cfg.update(kw)
    return cfg


# Origin: plan FT5 (A15). F0 step 9, bug 41: absorber.py AbscoCreator.create
# set "check_filenmae" (misspelled) after a glob found exactly one file,
# so check_filename still named the pattern and the creator then raised
# "HDF ABSCO filename does not exist" for a glob that matched.
def test_abscocreator_filename_glob(lam):
    a = build(creator.absorber.AbscoLegacy,
              **absco_cfg(lam, filename="{absco_base_path}/legacy/h2o_hitran1?.h5"))
    assert isinstance(a, rf.AbscoHdf)
    assert os.path.basename(a.file_name) == "h2o_hitran12.h5"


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
