#ifndef ABSCO_HDF_H
#define ABSCO_HDF_H
#include "absco.h"
#include "hdf_file.h"
#include "spectral_bound.h"
#include <blitz/array.h>
#include <vector>

namespace FullPhysics {
/****************************************************************/ /**
  This class is used to read the absco tables. This reads the HDF
  version of the files.

  Note that performance reasons we cache the data as we read it. The
  default cache is about 50 MB, which is a bit large but not too
  large. This can be adjusted if needed, either up for better
  performance or down for less memory.
*******************************************************************/
class AbscoHdf : public Absco {
public:
  enum InterpolationType : int {
    THROW_ERROR_IF_NOT_ON_WN_GRID = 0,
    NEAREST_NEIGHBOR_WN = 1
  };
  explicit AbscoHdf(const std::string& Fname, double Table_scale = 1.0,
                    int Cache_nline = 5000,
                    InterpolationType Itype = THROW_ERROR_IF_NOT_ON_WN_GRID);
  AbscoHdf(const std::string& Fname, const SpectralBound& Spectral_bound,
           const std::vector<double>& Table_scale, int Cache_nline = 5000,
           InterpolationType Itype = THROW_ERROR_IF_NOT_ON_WN_GRID);
  void load_file(const std::string& Fname);
  void load_file(const std::string& Fname, double Table_scale,
                 int Cache_nline = 5000);
  void load_file(const std::string& Fname, const SpectralBound& Spectral_bound,
                 const std::vector<double>& Table_scale,
                 int Cache_nline = 5000);
  ~AbscoHdf() override = default;
  int number_broadener() const override
  {
    return static_cast<int>(bname.size());
  }
  std::string broadener_name(int Broadener_index) const override
  {
    range_check(Broadener_index, 0, number_broadener());
    return bname[static_cast<std::size_t>(Broadener_index)];
  }
  blitz::Array<double, 1> broadener_vmr_grid(int Broadener_index) const override
  {
    range_check(Broadener_index, 0, number_broadener());
    return bvmr[static_cast<std::size_t>(Broadener_index)];
  }
  virtual const std::pair<double*, double*> wn_extent(double Wn_in) const;
  virtual void wn_extent(double Wn_in, double& X, double& Y) const;
  double table_scale(double wn) const override;
  blitz::Array<double, 1> pressure_grid() const override { return pgrid; }
  blitz::Array<double, 2> temperature_grid() const override { return tgrid; }
  blitz::Array<double, 1> wavenumber_grid() const { return wngrid; }
  bool have_data(double wn) const override;
  int wn_index(double Wn_in) const;
  bool is_float() const override { return is_float_; }
  virtual std::string file_name() const { return hfile->file_name(); }
  void print(std::ostream& Os) const override;

  blitz::Array<double, 3> read_double(double wn) const override;
  blitz::Array<float, 3> read_float(double wn) const override;
private:
  void load_file();
  bool is_float_ = false;
  int cache_nline = 0;
  InterpolationType itype_{};
  std::vector<blitz::Array<double, 1>> bvmr;
  boost::shared_ptr<HdfFile> hfile;
  mutable int cache_double_lbound = 0;
  mutable int cache_double_ubound = 0;
  mutable int cache_float_lbound = 0;
  mutable int cache_float_ubound = 0;
  template<class T> void bound_set(int lbound, int sz) const;
  mutable blitz::Array<double, 4> read_cache_double;
  mutable blitz::Array<float, 4> read_cache_float;
  template<class T> blitz::Array<T, 4>& read_cache() const;
  template<class T> void read_block(int i) const;
  std::string field_name;
  std::vector<std::string> bname;
  blitz::Array<double, 1> pgrid;
  blitz::Array<double, 2> tgrid;
  blitz::Array<double, 1> wngrid;
  SpectralBound sb;
  std::vector<double> table_scale_;
  blitz::Array<double, 2> extent_range;
  blitz::Array<int, 2> extent_index;
  // This just points to front of wn. We store this here so
  // don't need to keep calculating this.
  double* wnfront = nullptr;
  AbscoHdf() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

template<> inline blitz::Array<double, 4>& AbscoHdf::read_cache<double>() const
{
  return read_cache_double;
}

template<> inline blitz::Array<float, 4>& AbscoHdf::read_cache<float>() const
{
  return read_cache_float;
}

template<> inline void AbscoHdf::bound_set<double>(int lbound, int sz) const
{
  cache_double_lbound = lbound;
  cache_double_ubound = lbound + sz;
}

template<> inline void AbscoHdf::bound_set<float>(int lbound, int sz) const
{
  cache_float_lbound = lbound;
  cache_float_ubound = lbound + sz;
}

}

FP_EXPORT_KEY(AbscoHdf);
#endif
