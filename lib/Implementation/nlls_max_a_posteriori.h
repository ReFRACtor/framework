#ifndef NLLS_MAX_A_POSTERIORI_H
#define NLLS_MAX_A_POSTERIORI_H
#include <max_a_posteriori.h>
#include <nlls_problem.h>
#include <nlls_problem_state.h>
#include <boost/shared_ptr.hpp>

namespace FullPhysics {
/******************************************************************
  This class casts a maximum a posteriori problem into the
  Nonlinear Least Squares problem.
*******************************************************************/
class NLLSMaxAPosteriori : virtual public NLLSProblem,
                           virtual public NLLSProblemState {

public:
  //-----------------------------------------------------------------------
  /// Constructor
  //-----------------------------------------------------------------------

  explicit NLLSMaxAPosteriori(const boost::shared_ptr<MaxAPosteriori>& map)
    : NLLSProblem(), NLLSProblemState(), MAP(map)
  {
  }

  ~NLLSMaxAPosteriori() override = default;

  //-----------------------------------------------------------------------
  /// Return the residual of the NLLS problem
  /// at the current set point
  ///
  /// \return Residual
  //-----------------------------------------------------------------------

  blitz::Array<double, 1> residual() override;

  //-----------------------------------------------------------------------
  /// Return the Jacobian of the residual of the NLLS problem
  /// at the current set point.
  ///
  /// \return The Jacobian of the cost function.
  //-----------------------------------------------------------------------

  blitz::Array<double, 2> jacobian() override;

  //-----------------------------------------------------------------------
  /// Return the size of the residual that will be returned by residual()
  //-----------------------------------------------------------------------

  int residual_size() const override
  {
    return MAP->measurement_size() + MAP->expected_parameter_size();
  }

  //-----------------------------------------------------------------------
  /// Return the expected size of the parameter X.
  //-----------------------------------------------------------------------

  int expected_parameter_size() const override
  {
    return MAP->expected_parameter_size();
  }

  //-----------------------------------------------------------------------
  /// Sets the problem at a new point in the parameter space.
  ///
  /// \param x Input value
  //-----------------------------------------------------------------------

  void parameters(const blitz::Array<double, 1>& x) override;

  //-----------------------------------------------------------------------
  /// Just returns the current values of parameters.
  /// This method is redefined here (see the root base
  /// class) because of a compiler bug; otherwise, there
  /// should be no need for its redefinition.
  ///
  /// \return Current parameter values
  //-----------------------------------------------------------------------

  blitz::Array<double, 1> parameters() const override
  {
    return NLLSProblemState::parameters();
  }

  boost::shared_ptr<MaxAPosteriori> max_a_posteriori() { return MAP; }

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os) const override { Os << "NLLSMaxAPosteriori"; }


protected:
  boost::shared_ptr<MaxAPosteriori> MAP;
  NLLSMaxAPosteriori() = default;
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(NLLSMaxAPosteriori);
#endif
