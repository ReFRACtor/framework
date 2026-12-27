// Table entries for the radiative transfer classes not in the fixtures,
// built on the lambertian fixture's atmosphere. Each RT brings its
// driver, and the drivers the Fortran interface classes
// (first_order_interface_serialization.cc and the LIDORT, VLIDORT and
// 2stream ones), which have no table entry of their own: they are
// serialized only as part of a driver.
#include "serialize_all_instances.h"
#include "atmosphere_standard.h"
#include "aerosol_optical.h"
#include "chapman_boa_rt.h"
#include "first_order_rt.h"
#include "l_rad_rt.h"
#include "lsi_rt.h"
#include "optical_properties_lsi.h"
#include "optical_properties_wrt_input.h"
#include "optical_properties_wrt_rt.h"
#include "pca_rt.h"
#include "spectral_window.h"
#include "stokes_coefficient_constant.h"
#include "vlidort_rt.h"
#include "first_order_driver.h"
#include "first_order_interface.h"
#include "lidort_interface_masters.h"
#include "lidort_rt.h"
#include "twostream_driver.h"
#include "twostream_rt.h"
#include "vlidort_interface_masters.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";
const double wn = 13000.0;

boost::shared_ptr<AtmosphereStandard> atm()
{
  return fixture_object<AtmosphereStandard>(lamb, "atmosphere");
}

boost::shared_ptr<StokesCoefficient> stokes()
{
  return fixture_find<StokesCoefficient>(lamb, "StokesCoefficientConstant");
}

Array<double, 1> angle(double V)
{
  Array<double, 1> r(3);
  r = V;
  return r;
}

// One VlidortRt and one thermal FirstOrderRt, made once: four entries
// take their driver or interface, and a construction takes most of a
// second in Debug.
boost::shared_ptr<VlidortRt> shared_vlidort()
{
  static boost::shared_ptr<VlidortRt> r = boost::make_shared<VlidortRt>(
      atm(), stokes(), angle(30), angle(10), angle(20), false, 4, 8, false);
  return r;
}

void check_rt_single_wn(const RadiativeTransferSingleWn& A,
                        const RadiativeTransferSingleWn& B)
{
  BOOST_CHECK_MATRIX_CLOSE_TOL(A.stokes_single_wn(wn, 0),
                               B.stokes_single_wn(wn, 0), 1e-12);
}

template<class T> boost::shared_ptr<T> opt_prop()
{
  auto r = boost::make_shared<T>();
  auto a = atm();
  r->initialize(DoubleWithUnit(wn, units::inv_cm), 0, a->absorber_ptr(),
                a->rayleigh_ptr(), a->aerosol_ptr());
  return r;
}

void check_opt_prop(const OpticalProperties& A, const OpticalProperties& B)
{
  BOOST_CHECK_MATRIX_CLOSE(A.total_optical_depth().value(),
                           B.total_optical_depth().value());
  BOOST_CHECK_MATRIX_CLOSE(A.total_single_scattering_albedo().value(),
                           B.total_single_scattering_albedo().value());
}
}

void FullPhysics::add_serialize_instances_rt(SerializeInstanceTable& T)
{
  const std::string a = "rt";
  add_object<VlidortRt>(
      T, a, "VlidortRt",
      [] {
        return boost::make_shared<VlidortRt>(atm(), stokes(), angle(30),
                                             angle(10), angle(20), false, 4, 8,
                                             false);
      },
      check_rt_single_wn);
  add_object<FirstOrderRt>(
      T, a, "FirstOrderRt",
      [] {
        return boost::make_shared<FirstOrderRt>(atm(), stokes(), angle(30),
                                                angle(10), angle(20), 8, 16);
      },
      check_rt_single_wn);
  // Its caches aren't serialized, so the atmosphere's entries for them
  // aren't written; load() registers new ones.
  add_object<ChapmanBoaRT>(T, a, "ChapmanBoaRT", [] {
    return boost::make_shared<ChapmanBoaRT>(atm(), angle(30));
  });
  add_object<PCARt>(T, a, "PCARt", [] {
    return boost::make_shared<PCARt>(
        atm(), "CO2", PCABinning::Method::UVVSWIR_V4, 11, 4, stokes(),
        angle(30), angle(10), angle(20), 8, 16);
  });
  add_object<
      LRadRtFixedStokesCoefficient>(T, a, "LRadRtFixedStokesCoefficient", [] {
    auto rt = fixture_find<LsiRt>(lamb, "LsiRt");
    auto sw = fixture_object<SpectralWindow>(lamb, "spectral_window");
    auto lt =
        boost::dynamic_pointer_cast<RadiativeTransferFixedStokesCoefficient>(
            rt->low_stream_radiative_transfer());
    return boost::make_shared<LRadRtFixedStokesCoefficient>(
        lt, atm(), 4, sw->spectral_bound(), angle(30), angle(10), angle(20),
        false);
  }).print_name = "LRadRt";
  add_object<OpticalPropertiesWrtRt>(
      T, a, "OpticalPropertiesWrtRt",
      [] { return opt_prop<OpticalPropertiesWrtRt>(); }, check_opt_prop)
      .print_name = "OpticalProperties";
  add_object<OpticalPropertiesWrtInput>(
      T, a, "OpticalPropertiesWrtInput",
      [] { return opt_prop<OpticalPropertiesWrtInput>(); }, check_opt_prop)
      .print_name = "OpticalProperties";
  add_object<OpticalPropertiesLsi>(
      T, a, "OpticalPropertiesLsi",
      [] {
        auto o = opt_prop<OpticalPropertiesWrtRt>();
        return boost::make_shared<OpticalPropertiesLsi>(
            OpticalPropertiesLsi::pack(o), wn,
            boost::dynamic_pointer_cast<AerosolOptical>(atm()->aerosol_ptr()),
            o->number_gas_particles(), o->number_aerosol_particles());
      },
      check_opt_prop)
      .print_name = "OpticalProperties";
  // The optical properties are computed at construction (absorption
  // table interpolation, Rayleigh and aerosol optical depths), and the
  // last bits of such results can differ between machines.
  for(auto& e : T)
    if(e.name == "OpticalPropertiesWrtRt" ||
       e.name == "OpticalPropertiesWrtInput" ||
       e.name == "OpticalPropertiesLsi")
      e.fresh_write_machine_dependent =
          "optical properties computed at construction";

  // The drivers, and the Fortran interface classes, which are serialized
  // only as members of a driver (through a pointer of their own type, so
  // their names aren't in the archives). first_order_interface_serialization.cc
  // had no round trip before this table.
  const std::string fi = "rt_interface";
  add_object<FirstOrderDriver>(T, fi, "FirstOrderDriver", [] {
    static auto r = boost::make_shared<FirstOrderRt>(
        atm(), stokes(), angle(30), angle(10), angle(20), 8, 16, true, true);
    return r->rt_driver();
  }).print_name = "SpurrRtDriver";
  add_object<VLidortRtDriver>(T, fi, "VLidortRtDriver", [] {
    return shared_vlidort()->rt_driver();
  }).print_name = "SpurrRtDriver";
  add_object<VLidortBrdfDriver>(T, fi, "VLidortBrdfDriver", [] {
    return shared_vlidort()->brdf_driver();
  }).print_name = "SpurrBrdfDriver";
  add_object<LidortBrdfDriver>(T, fi, "LidortBrdfDriver", [] {
    return fixture_find<LidortRt>(lamb, "LidortRt")->brdf_driver();
  }).print_name = "SpurrBrdfDriver";
  add_object<TwostreamBrdfDriver>(T, fi, "TwostreamBrdfDriver", [] {
    return fixture_find<TwostreamRt>(lamb, "TwostreamRt")->brdf_driver();
  }).print_name = "SpurrBrdfDriver";
  // Small sizes: the fixture's takes 3 s to round trip in Debug.
  add_object<Twostream_Lps_Master>(T, fi, "Twostream_Lps_Master", [] {
    return boost::make_shared<Twostream_Lps_Master>(
        5, 10, 25, 1, 1, 1, 1, 1, 3, 1, 1, 5, 10, 1, 1, 1, 6371.0, 1);
  });
  add_object<Twostream_Ls_Brdf_Supplement>(
      T, fi, "Twostream_Ls_Brdf_Supplement", [] {
        return fixture_find<TwostreamRt>(lamb, "TwostreamRt")
            ->rt_driver()
            ->brdf_interface();
      });
  add_object<Lidort_Lps_Masters>(T, fi, "Lidort_Lps_Masters", [] {
    return fixture_find<LidortRt>(lamb, "LidortRt")
        ->rt_driver()
        ->lidort_interface();
  });
  add_object<Brdf_Lin_Sup_Masters>(T, fi, "Brdf_Lin_Sup_Masters", [] {
    return fixture_find<LidortRt>(lamb, "LidortRt")
        ->rt_driver()
        ->lidort_brdf_interface();
  });
  add_object<VLidort_Lps_Masters>(T, fi, "VLidort_Lps_Masters", [] {
    return shared_vlidort()->rt_driver()->vlidort_interface();
  });
  add_object<VBrdf_Linsup_Masters>(T, fi, "VBrdf_Linsup_Masters", [] {
    return shared_vlidort()->rt_driver()->vlidort_brdf_interface();
  });
  // The other LIDORT and VLIDORT interface classes aren't held by a driver;
  // a default constructed one is written and read back.
  add_object<Lidort_Inputs>(T, fi, "Lidort_Inputs",
                            [] { return boost::make_shared<Lidort_Inputs>(); });
  add_object<Lidort_Masters>(T, fi, "Lidort_Masters", [] {
    return boost::make_shared<Lidort_Masters>();
  });
  add_object<Lidort_L_Inputs>(T, fi, "Lidort_L_Inputs", [] {
    return boost::make_shared<Lidort_L_Inputs>();
  });
  add_object<Lidort_Lcs_Masters>(T, fi, "Lidort_Lcs_Masters", [] {
    return boost::make_shared<Lidort_Lcs_Masters>();
  });
  add_object<Brdf_Sup_Masters>(T, fi, "Brdf_Sup_Masters", [] {
    return boost::make_shared<Brdf_Sup_Masters>();
  });
  add_object<VLidort_Inputs>(T, fi, "VLidort_Inputs", [] {
    return boost::make_shared<VLidort_Inputs>();
  });
  add_object<VLidort_Masters>(T, fi, "VLidort_Masters", [] {
    return boost::make_shared<VLidort_Masters>();
  });
  add_object<VLidort_L_Inputs>(T, fi, "VLidort_L_Inputs", [] {
    return boost::make_shared<VLidort_L_Inputs>();
  });
  add_object<VLidort_Lcs_Masters>(T, fi, "VLidort_Lcs_Masters", [] {
    return boost::make_shared<VLidort_Lcs_Masters>();
  });
  add_object<VBrdf_Sup_Masters>(T, fi, "VBrdf_Sup_Masters", [] {
    return boost::make_shared<VBrdf_Sup_Masters>();
  });
  // bug 84: made with inputs, read back through the default constructor
  add_object<Lidort_Brdf_Sup_Accessories>(
      T, fi, "Lidort_Brdf_Sup_Accessories", [] {
        auto brdf = boost::make_shared<Brdf_Sup_Inputs>();
        auto fixin = boost::make_shared<Lidort_Fixed_Inputs>();
        auto modin = boost::make_shared<Lidort_Modified_Inputs>();
        return boost::make_shared<Lidort_Brdf_Sup_Accessories>(brdf, fixin,
                                                               modin);
      });
  add_object<VLidort_Vbrdf_Sup_Accessories>(
      T, fi, "VLidort_Vbrdf_Sup_Accessories", [] {
        auto brdf = boost::make_shared<VBrdf_Sup_Inputs>();
        auto fixin = boost::make_shared<VLidort_Fixed_Inputs>();
        auto modin = boost::make_shared<VLidort_Modified_Inputs>();
        return boost::make_shared<VLidort_Vbrdf_Sup_Accessories>(fixin, modin,
                                                                 brdf);
      });
  // first_order_interface_serialization.cc, with the sizes FirstOrderDriver
  // uses for one geometry and 5 layers.
  const int geo = 1, lay = 5, part = 1, fine = 4, mom = 8, ulev = 1, wfs = 3;
  add_object<Fo_Sswpgeometry_Master>(T, fi, "Fo_Sswpgeometry_Master", [=] {
    return boost::make_shared<Fo_Sswpgeometry_Master>(
        geo, 1, 1, 1, lay, part, fine, geo, 1, 1, 1, lay, fine, 0);
  });
  add_object<Fo_Dtwpgeometry_Master>(T, fi, "Fo_Dtwpgeometry_Master", [=] {
    return boost::make_shared<Fo_Dtwpgeometry_Master>(geo, lay, part, fine, geo,
                                                      lay, 0, fine);
  });
  add_object<Fo_Scalarss_Spherfuncs>(T, fi, "Fo_Scalarss_Spherfuncs", [=] {
    return boost::make_shared<Fo_Scalarss_Spherfuncs>(mom, geo, mom, geo);
  });
  add_object<Fo_Scalarss_Rtcalcs_I>(T, fi, "Fo_Scalarss_Rtcalcs_I", [=] {
    return boost::make_shared<Fo_Scalarss_Rtcalcs_I>(
        geo, lay, part, fine, mom, ulev, geo, lay, mom, ulev, 0);
  });
  add_object<Fo_Scalarss_Rtcalcs_Ilps>(T, fi, "Fo_Scalarss_Rtcalcs_Ilps", [=] {
    return boost::make_shared<Fo_Scalarss_Rtcalcs_Ilps>(
        geo, lay, part, fine, mom, ulev, wfs, geo, lay, mom, ulev, 0, 1, 1, 0,
        1);
  });
  add_object<Fo_Thermal_Rtcalcs_I>(T, fi, "Fo_Thermal_Rtcalcs_I", [=] {
    return boost::make_shared<Fo_Thermal_Rtcalcs_I>(geo, lay, part, fine, ulev,
                                                    geo, lay, ulev, 0);
  });
  add_object<Fo_Thermal_Rtcalcs_Ilps>(T, fi, "Fo_Thermal_Rtcalcs_Ilps", [=] {
    return boost::make_shared<Fo_Thermal_Rtcalcs_Ilps>(
        geo, lay, part, fine, ulev, wfs, geo, lay, ulev, 0, 1, 1);
  });

  // The LIDORT and VLIDORT interface classes are written as the bytes of
  // a Fortran unformatted file (lidort_interface_masters_serialization.cc):
  // the compiler's record layout, in the machine's byte order, and
  // components the Fortran never sets can hold whatever was in memory.
  // The drivers hold one of them.
  for(auto& e : T)
    if(e.area == fi &&
       (e.name.starts_with("Lidort_") || e.name.starts_with("VLidort_") ||
        e.name.starts_with("Brdf_") || e.name.starts_with("VBrdf_") ||
        e.name == "VLidortRtDriver" || e.name == "VLidortBrdfDriver" ||
        e.name == "LidortBrdfDriver"))
      e.fresh_write_machine_dependent = "Fortran unformatted record image";
}
