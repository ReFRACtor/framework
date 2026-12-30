#include "state_mapping_basis_matrix.h"
#include "linear_algebra.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void StateMappingBasisMatrix::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(StateMapping) & FP_NVP_(basis_matrix) &
      FP_NVP_(inverse_basis_matrix);
}

FP_IMPLEMENT(StateMappingBasisMatrix);

//-----------------------------------------------------------------------
/// Constructor. This takes a matrix that maps from the retrieval grid
/// to the forward model grid. This will be m x n, with m the size of
/// the forward grid and n the size of the retrieval grid (so m > n).
///
/// When comparing with py_retrieve, note that this is the transpose
/// of the basis matrix it uses.
//-----------------------------------------------------------------------

StateMappingBasisMatrix::StateMappingBasisMatrix(
    const blitz::Array<double, 2> Basis_matrix)
  : basis_matrix_(Basis_matrix.copy())
{
  if(Basis_matrix.rows() == 0 || Basis_matrix.cols() == 0)
    throw Exception("Basis matrix is size 0");
  inverse_basis_matrix_.reference(generalized_inverse(basis_matrix_));
}

//-----------------------------------------------------------------------
/// Most of the time you want to have StateMappingBasisMatrix
/// calculate the inverse. However for comparing against old muses-py
/// it can be useful to use the muses-py inverse. This typically has
/// round off differences, and by using the same matrix we can
/// directly compare results without needing to account for the
/// differences in the matrixes.
//-----------------------------------------------------------------------

StateMappingBasisMatrix::StateMappingBasisMatrix(
    const blitz::Array<double, 2> Basis_matrix,
    const blitz::Array<double, 2>& Inverse_basis_matrix)
  : basis_matrix_(Basis_matrix.copy()),
    inverse_basis_matrix_(Inverse_basis_matrix.copy())
{
  if(Basis_matrix.rows() == 0 || Basis_matrix.cols() == 0)
    throw Exception("Basis matrix is size 0");
  if(Inverse_basis_matrix.rows() != Basis_matrix.cols() ||
     Inverse_basis_matrix.cols() != Basis_matrix.rows()) {
    Exception e;
    e << "Inverse_basis_matrix is " << Inverse_basis_matrix.rows() << " x "
      << Inverse_basis_matrix.cols() << ", but needs to be "
      << Basis_matrix.cols() << " x " << Basis_matrix.rows()
      << " for a basis matrix of " << Basis_matrix.rows() << " x "
      << Basis_matrix.cols();
    throw e;
  }
}

//-----------------------------------------------------------------------
/// Go to forward model grid
//-----------------------------------------------------------------------

ArrayAd<double, 1> StateMappingBasisMatrix::mapped_state(
    const ArrayAd<double, 1>& retrieval_values) const
{
  blitz::firstIndex i1;
  blitz::secondIndex i2;
  if(retrieval_values.rows() != basis_matrix_.cols()) {
    Exception e("retrieval_values size needs to match basis matrix cols\n");
    e << "retrieval_values shape: " << retrieval_values.rows() << "\n"
      << "basis_matrix shape: " << basis_matrix_.rows() << " x "
      << basis_matrix_.cols() << "\n";
    throw e;
  }
  blitz::Array<AutoDerivative<double>, 1> r(basis_matrix_.rows());
  blitz::Array<AutoDerivative<double>, 2> a(basis_matrix_.shape());
  a = auto_derivative(basis_matrix_);
  blitz::Array<AutoDerivative<double>, 1> b = retrieval_values.to_array();
  r = blitz::sum(a(i1, i2) * b(i2), i2);
  return r;
}

//-----------------------------------------------------------------------
/// Go to retrieval grid
//-----------------------------------------------------------------------

ArrayAd<double, 1> StateMappingBasisMatrix::retrieval_state(
    const ArrayAd<double, 1>& initial_values) const
{
  blitz::firstIndex i1;
  blitz::secondIndex i2;
  if(initial_values.rows() != inverse_basis_matrix_.cols()) {
    Exception e(
        "initial_values size needs to match inverse basis matrix cols\n");
    e << "initial_values shape: " << initial_values.rows() << "\n"
      << "inverse_basis_matrix shape: " << inverse_basis_matrix_.rows() << " x "
      << inverse_basis_matrix_.cols() << "\n";
    throw e;
  }
  blitz::Array<AutoDerivative<double>, 1> r(inverse_basis_matrix_.rows());
  blitz::Array<AutoDerivative<double>, 2> a(inverse_basis_matrix_.shape());
  a = auto_derivative(inverse_basis_matrix_);
  blitz::Array<AutoDerivative<double>, 1> b = initial_values.to_array();
  r = blitz::sum(a(i1, i2) * b(i2), i2);
  return r;
}

//-----------------------------------------------------------------------
/// Size of the retrieval grid. N has to be the size of the forward model
/// grid.
//-----------------------------------------------------------------------

int StateMappingBasisMatrix::retrieval_size(int N) const
{
  if(N != inverse_basis_matrix_.cols()) {
    Exception e;
    e << "The forward model grid of the basis matrix has "
      << inverse_basis_matrix_.cols() << " values, not " << N;
    throw e;
  }
  return inverse_basis_matrix_.rows();
}
