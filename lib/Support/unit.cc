#include "unit.h"
#include "fp_exception.h"
#include <cmath>
#include "fp_serialize_support.h"
#include "boost_rational_serialize_support.h"
#include <charconv>
#include <optional>
#include <string_view>
#include <utility>
#include <vector>
using namespace FullPhysics;

template<class Archive>
void Unit::serialize(Archive& ar, [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(Unit);
  ar& FP_NVP_(base_unit_powers) & FP_NVP_(conversion_to_si) & FP_NVP_(name);
}

FP_IMPLEMENT(Unit);

//-----------------------------------------------------------------------
/// Create a unit. This takes string giving the name (e.g., "m",
/// "m^2"), a factor to convert to SI units, and the power of each of
/// the base units.
//-----------------------------------------------------------------------

Unit::Unit(const std::string& Name, double Conversion_to_si,
           const boost::rational<int>& Length_power,
           const boost::rational<int>& Mass_power,
           const boost::rational<int>& Time_power,
           const boost::rational<int>& Temperature_power,
           const boost::rational<int>& Current_power,
           const boost::rational<int>& Amount_power,
           const boost::rational<int>& Luminous_intensity_power,
           const boost::rational<int>& Solid_angle_power,
           const boost::rational<int>& Angle_power,
           const boost::rational<int>& Photon_count_power,
           const boost::rational<int>& Sample_index)
  : conversion_to_si_(Conversion_to_si), name_(Name)
{
  base_unit_powers_[0] = Length_power;
  base_unit_powers_[1] = Mass_power;
  base_unit_powers_[2] = Time_power;
  base_unit_powers_[3] = Temperature_power;
  base_unit_powers_[4] = Current_power;
  base_unit_powers_[5] = Amount_power;
  base_unit_powers_[6] = Luminous_intensity_power;
  base_unit_powers_[7] = Solid_angle_power;
  base_unit_powers_[8] = Angle_power;
  base_unit_powers_[9] = Photon_count_power;
  base_unit_powers_[10] = Sample_index;
}

//-----------------------------------------------------------------------
/// Create a unit. This variation takes name and applies it to a
/// passed in unit. This allows you to do things like:
///  Unit meter_sq("m ^ 2", meter * meter);
//-----------------------------------------------------------------------

Unit::Unit(const std::string& Name, const Unit& Dunit)
  : base_unit_powers_(Dunit.base_unit_powers()),
    conversion_to_si_(Dunit.conversion_to_si()), name_(Name)
{
}

//-----------------------------------------------------------------------
/// Default constructor. This creates a dimensionless unit.
//-----------------------------------------------------------------------
Unit::Unit() : conversion_to_si_(1.0)
{
  for(int i = 0; i < number_base_unit; ++i)
    base_unit_powers_[static_cast<std::size_t>(i)] = 0;
}

//-----------------------------------------------------------------------
/// Variation of constructor that uses parse on the given string to
/// determine the units.
//-----------------------------------------------------------------------

Unit::Unit(const std::string& Name_to_parse)
{
  *this = parse(Name_to_parse);
}

//-----------------------------------------------------------------------
/// Multiple two units together.
//-----------------------------------------------------------------------

Unit& Unit::operator*=(const Unit& Dunit)
{
  name_ += " " + Dunit.name();
  conversion_to_si_ *= Dunit.conversion_to_si();
  for(int i = 0; i < number_base_unit; ++i)
    base_unit_powers_[static_cast<std::size_t>(i)] +=
        Dunit.base_unit_powers()[static_cast<std::size_t>(i)];
  return *this;
}

//-----------------------------------------------------------------------
/// Scale a unit.
//-----------------------------------------------------------------------
Unit& Unit::operator*=(double Scale_factor)
{
  name_ = "";
  conversion_to_si_ *= Scale_factor;
  return *this;
}

Unit& Unit::operator/=(double Scale_factor)
{
  name_ = "";
  conversion_to_si_ /= Scale_factor;
  return *this;
}

//-----------------------------------------------------------------------
/// Divide two units.
//-----------------------------------------------------------------------

Unit& Unit::operator/=(const Unit& Dunit)
{
  name_ += " / (" + Dunit.name() + ")";
  conversion_to_si_ /= Dunit.conversion_to_si();
  for(int i = 0; i < number_base_unit; ++i)
    base_unit_powers_[static_cast<std::size_t>(i)] -=
        Dunit.base_unit_powers()[static_cast<std::size_t>(i)];
  return *this;
}

//-----------------------------------------------------------------------
/// Test for equality. This does *not* verify that the name is the
/// same, instead we verify that the underlying units described are
/// the same (i.e., they are commensurate and have same
/// conversion_to_si factor)
//-----------------------------------------------------------------------

bool Unit::operator==(const Unit& U) const
{
  return (is_commensurate(U) &&
          fabs(conversion_to_si() / U.conversion_to_si() - 1.0) < 1e-8);
}

//-----------------------------------------------------------------------
/// Print to a stream.
//-----------------------------------------------------------------------

void Unit::print(std::ostream& Os) const
{
  Os << "Unit:\n"
     << "  Name: " << name_ << "\n"
     << "  Conversion to SI: " << conversion_to_si_ << "\n"
     << "  Unit powers: (";
  for(int i = 0; i < number_base_unit - 1; ++i)
    Os << base_unit_powers_[static_cast<std::size_t>(i)] << ", ";
  Os << base_unit_powers_[number_base_unit - 1] << ")\n";
}

//-----------------------------------------------------------------------
// Take a dynamic unit
//-----------------------------------------------------------------------

Unit FullPhysics::pow(const Unit& Dunit, const boost::rational<int>& Exponent)
{
  return Unit(
      "",
      ::pow(Dunit.conversion_to_si(), boost::rational_cast<double>(Exponent)),
      Dunit.base_unit_powers()[0] * Exponent,
      Dunit.base_unit_powers()[1] * Exponent,
      Dunit.base_unit_powers()[2] * Exponent,
      Dunit.base_unit_powers()[3] * Exponent,
      Dunit.base_unit_powers()[4] * Exponent,
      Dunit.base_unit_powers()[5] * Exponent,
      Dunit.base_unit_powers()[6] * Exponent,
      Dunit.base_unit_powers()[7] * Exponent,
      Dunit.base_unit_powers()[8] * Exponent,
      Dunit.base_unit_powers()[9] * Exponent,
      Dunit.base_unit_powers()[10] * Exponent);
}

//-----------------------------------------------------------------------
/// Return conversion factor to go from one unit to another. This
/// throws an exception of the units aren't commensurate.
//-----------------------------------------------------------------------

double FullPhysics::conversion(const Unit& Dunit_from, const Unit& Dunit_to)
{
  if(Dunit_from.base_unit_powers() != Dunit_to.base_unit_powers()) {
    Exception e;
    e << "Attempt to convert between Units that are not commensurate.\n"
      << "From unit:\n"
      << Dunit_from << "To unit:\n"
      << Dunit_to << "\n";
    throw e;
  }
  return Dunit_from.conversion_to_si() / Dunit_to.conversion_to_si();
}

namespace {

template<class T>
using SymbolTable = std::vector<std::pair<std::string_view, T>>;

/// The names of the base units.
const SymbolTable<Unit>& base_unit_table()
{
  using namespace units;
  static const SymbolTable<Unit> res{{"m", m},
                                     {"meter", m},
                                     {"Meters", m},
                                     {"micron", micron},
                                     {"Microns", micron},
                                     {"um", micron},
                                     {"g", g},
                                     {"gram", g},
                                     {"s", s},
                                     {"second", s},
                                     {"Second", s},
                                     {"sec", s},
                                     {"day", day},
                                     {"year", year},
                                     {"K", K},
                                     {"A", A},
                                     {"mol", mol},
                                     {"mole", mol},
                                     {"cd", cd},
                                     {"sr", sr},
                                     {"rad", rad},
                                     {"deg", deg},
                                     {"Degrees", deg},
                                     {"ph", ph},
                                     {"Ph", ph},
                                     {"sample_index", sample_index},
                                     {"dimensionless", dimensionless},
                                     {"mixed_units", mixed_units},
                                     {"N", N},
                                     {"Pa", Pa},
                                     {"bar", bar},
                                     {"mbar", mbar},
                                     {"J", J},
                                     {"W", W},
                                     {"Wavenumbers", inv_cm},
                                     {"Meters per second", m / s}};
  return res;
}

/// The names of the prefixes.
const SymbolTable<double>& prefix_table()
{
  static const SymbolTable<double> res{
      {"Y", 1e24},      {"yotta", 1e24}, {"Z", 1e21},     {"zetta", 1e21},
      {"E", 1e18},      {"exa", 1e18},   {"P", 1e15},     {"peta", 1e15},
      {"T", 1e12},      {"tera", 1e12},  {"G", 1e9},      {"giga", 1e9},
      {"M", 1e6},       {"mega", 1e6},   {"k", 1000},     {"kilo", 1000},
      {"h", 100},       {"hecto", 100},  {"da", 10},      {"deca", 10},
      {"d", 1e-1},      {"deci", 1e-1},  {"c", 1e-2},     {"centi", 1e-2},
      {"m", 1e-3},      {"milli", 1e-3}, {"micro", 1e-6}, {"n", 1e-9},
      {"nano", 1e-9},   {"p", 1e-12},    {"pico", 1e-12}, {"f", 1e-15},
      {"femto", 1e-15}, {"a", 1e-18},    {"atto", 1e-18}, {"z", 1e-21},
      {"zepto", 1e-21}, {"y", 1e-24},    {"yocto", 1e-24}};
  return res;
}

/****************************************************************/ /**
  Recursive descent parser for units. The grammar is

      exp        = ws subexp { ( ws "*" ws | " " { " " } ) subexp } ws
      subexp     = term { ws "/" ws term }
      term       = ( unit [ group ] | group ) [ power ] [ brace_power ]
      group      = "(" ws exp ws ")"
      power      = ws "^" ws int
      brace_power = ws "^" ws "{" ws int ws "}"
      unit       = prefixunit [ base_unit ] | base_unit
      prefixunit = prefix base_unit

  where ws is any number of blanks. A name is the longest one of its table
  that matches. A rule that doesn't match leaves the position where it was.
*******************************************************************/

class UnitParser {
public:
  explicit UnitParser(std::string_view S) : s(S) {}
  std::optional<Unit> exp()
  {
    const std::size_t start = pos;
    skip_blank();
    std::optional<Unit> res = subexp();
    if(!res) {
      pos = start;
      return res;
    }
    while(true) {
      const std::size_t before = pos;
      skip_blank();
      const bool blank = pos != before;
      if(literal('*'))
        skip_blank();
      else if(!blank)
        break;
      const std::optional<Unit> v = subexp();
      if(!v) {
        pos = before;
        break;
      }
      *res *= *v;
    }
    skip_blank();
    return res;
  }

  /// What is not parsed yet.
  std::string_view rest() const { return s.substr(pos); }
private:
  std::string_view s;
  std::size_t pos = 0;

  void skip_blank()
  {
    while(pos < s.size() && s[pos] == ' ')
      ++pos;
  }

  bool literal(char C)
  {
    if(pos >= s.size() || s[pos] != C)
      return false;
    ++pos;
    return true;
  }

  template<class T> const T* symbol(const SymbolTable<T>& Table)
  {
    const std::pair<std::string_view, T>* best = nullptr;
    for(const auto& e : Table)
      if(rest().starts_with(e.first) &&
         (!best || e.first.size() > best->first.size()))
        best = &e;
    if(!best)
      return nullptr;
    pos += best->first.size();
    return &best->second;
  }

  std::optional<int> integer()
  {
    std::string_view t = rest();
    // from_chars takes a "-" but not a "+"
    const bool plus = t.starts_with('+');
    if(plus)
      t.remove_prefix(1);
    if(plus && t.starts_with('-'))
      return std::nullopt;
    int res = 0;
    const auto [end, err] = std::from_chars(t.data(), t.data() + t.size(), res);
    if(err != std::errc())
      return std::nullopt;
    pos = static_cast<std::size_t>(end - s.data());
    return res;
  }

  std::optional<Unit> unit()
  {
    const std::size_t start = pos;
    std::optional<Unit> res;
    if(const double* p = symbol(prefix_table())) {
      if(const Unit* u = symbol(base_unit_table())) {
        res.emplace();
        *res *= *p;
        *res *= *u;
      } else
        pos = start;
    }
    if(const Unit* u = symbol(base_unit_table())) {
      if(!res)
        res.emplace();
      *res *= *u;
    }
    return res;
  }

  std::optional<Unit> group()
  {
    const std::size_t start = pos;
    if(literal('(')) {
      // exp takes the blanks on both sides
      std::optional<Unit> res = exp();
      if(res && literal(')'))
        return res;
    }
    pos = start;
    return std::nullopt;
  }

  std::optional<int> power(bool Brace)
  {
    const std::size_t start = pos;
    skip_blank();
    if(literal('^')) {
      skip_blank();
      if(!Brace || literal('{')) {
        if(Brace)
          skip_blank();
        const std::optional<int> res = integer();
        if(res && !Brace)
          return res;
        skip_blank();
        if(res && literal('}'))
          return res;
      }
    }
    pos = start;
    return std::nullopt;
  }

  std::optional<Unit> term()
  {
    std::optional<Unit> res = unit();
    if(const std::optional<Unit> v = group()) {
      if(res)
        *res *= *v;
      else
        res = v;
    }
    if(!res)
      return res;
    if(const std::optional<int> p = power(false))
      res = pow(*res, *p);
    if(const std::optional<int> p = power(true))
      res = pow(*res, *p);
    return res;
  }

  std::optional<Unit> subexp()
  {
    std::optional<Unit> res = term();
    while(res) {
      const std::size_t before = pos;
      skip_blank();
      if(literal('/')) {
        skip_blank();
        if(const std::optional<Unit> v = term()) {
          *res /= *v;
          continue;
        }
      }
      pos = before;
      break;
    }
    return res;
  }
};

} // namespace

//-----------------------------------------------------------------------
/// Parse a string, and return a Unit that matches the given
/// units.
//-----------------------------------------------------------------------

Unit Unit::parse(const std::string& S)
{
  UnitParser parser(S);
  std::optional<Unit> result = parser.exp();
  if(result && parser.rest().empty()) {
    result->name(S);
    return *result;
  }
  Exception e;
  e << "Parsing of unit string '" << S << "' failed.\n"
    << "Parsing stopped at: '" << std::string(parser.rest()) << "'\n";
  throw e;
}
