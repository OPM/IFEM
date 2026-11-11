//==============================================================================
//!
//! \file PiolaOperators.h
//!
//! \date Apr 30 2024
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Various weak, discrete Piola-mapped operators.
//!
//==============================================================================

#ifndef PIOLA_OPERATORS_H_
#define PIOLA_OPERATORS_H_

#include "MatVec.h"
#include "EqualOrderOperators.h"

#include <array>

class FiniteElement;
class MxFiniteElement;
class Tensor;
class Vec3;


/*!
  \brief Common operators using Piola mapped discretizations.
  \details The operators use the block ordering used in the BlockElmMats class.
*/

class PiolaOperators
{
public:
  //! \brief Common weak operators using Piola mapped discretizations.
  class Weak
  {
  public:
    //! \brief Compute an advection term.
    //! \param[out] EM The element matrices to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] AC Advecting field
    //! \param[in] idx Matrix block indices
    //! \param[in] scale Scaling factor for contribution
    //! \param[in] cnvForm Form of advection operator
    static void Advection(Matrices& EM, const FiniteElement& fe,
                          const Vec3& AC,
                          const std::array<std::array<int,3>,3>& idx,
                          double scale = 1.0,
                          WeakOperators::ConvectionForm cnvForm = WeakOperators::CONVECTIVE);

    //! \brief Compute a (nonlinear) convection term.
    //! \param[out] EM The element matrix to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] U  Advecting field
    //! \param[in] dUdX Field gradient
    //! \param[in] idx Matrix block indices
    //! \param[in] scale Scaling factor for contribution
    //! \param[in] form Which form of the convective form to use
    static void Convection(Matrices& EM, const FiniteElement& fe,
                           const Vec3& U, const Tensor& dUdX,
                           const std::array<std::array<int,3>,3>& idx,
                           double scale,
                           WeakOperators::ConvectionForm form = WeakOperators::CONVECTIVE);

    //! \brief Compute a gradient term.
    //! \param[out] EM The element matrix to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] idx Matrix block indices
    //! \param[in] scale Scaling factor for contribution
    static void Gradient(Matrices& EM,
                         const FiniteElement& fe,
                         const std::array<int,3>& idx,
                         double scale = 1.0);

    //! \brief Compute an integration constraint.
    //! \param[out] EM The element matrix to add contribution to
    //! \param[in] idx Matrix block indices
    //! \param[in] fe The finite element to evaluate for
    static void ItgConstraint(std::vector<Matrix>& EM,
                              const FiniteElement& fe,
                              const std::array<int,3>& idx);

    //! \brief Compute a laplacian.
    //! \param[out] EM The element matrix to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] idx Matrix block indices
    //! \param[in] scale Scaling factor for contribution
    //! \param[in] stress Whether to add extra stress formulation terms
    static void Laplacian(Matrices& EM,
                          const FiniteElement& fe,
                          const std::array<std::array<int,3>,3>& idx,
                          double scale, bool stress);

    //! \brief Compute a laplacian with a coefficient tensor.
    //! \param[out] EM The element matrices to add contribution to
    //! \param[in] K The coefficient tensor
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] idx Index matrix for the blocks
    //! \param[in] scale Scaling factor for contribution
    static void LaplacianCoeff(Matrices& EM, const Matrix& K,
                               const FiniteElement& fe,
                               const std::array<std::array<int,3>,3>& idx,
                               double scale = 1.0);

    //! \brief Compute a mass term with a tensor coefficient.
    //! \param[out] EM The element matrices to add contribution to
    //! \param[in] C The coefficient tensor
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] idx Matrix block indices
    //! \param[in] scale Scaling factor for contribution
    //!
    //! \details The mass term couples each component of the trial function
    //! to the same component of the test function; this one couples them
    //! through \a C, a term whose coefficient is a tensor rather
    //! than a scalar.
    static bool MassCoeff(Matrices& EM, const Matrix& C,
                          const FiniteElement& fe,
                          const std::array<std::array<int,3>,3>& idx,
                          double scale = 1.0);

    //! \brief Compute a mass term.
    //! \param[out] EM The element matrices to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] idx Matrix block indices
    //! \param[in] scale Scaling factor for contribution
    static void Mass(Matrices& EM,
                     const FiniteElement& fe,
                     const std::array<std::array<int,3>,3>& idx,
                     double scale);

    //! \brief Compute a vector-source term.
    //! \param[out] EV The element vectors to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] f Vector with contributions
    //! \param idx Vector block indices
    //! \param[in] scale Scaling factor for contribution
    static void Source(Vectors& EV, const FiniteElement& fe,
                       const Vec3& f, const std::array<int,3>& idx,
                       double scale);
  };

  //! \brief Common weak residual operators using div-compatible discretizations.
  class Residual
  {
  public:
    //! \brief Compute a convection term in a residual vector.
    //! \param EV The element vector to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] U Advected field
    //! \param[in] dUdX Advected field gradient
    //! \param[in] UC Advecting field
    //! \param idx Vector block indices
    //! \param[in] scale Scaling factor for contribution
    //! \param[in] form Which form of the convective form to use
    static void Convection(Vectors& EV, const FiniteElement& fe,
                           const Vec3& U, const Tensor& dUdX,
                           const Vec3& UC,
                           const std::array<int,3>& idx, double scale,
                           WeakOperators::ConvectionForm form = WeakOperators::CONVECTIVE);

    //! \brief Compute a gradient term.
    //! \param[out] EV The element vector to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param idx Vector block indices
    //! \param[in] scale Scaling factor for contribution
    static void Gradient(Vectors& EV, const FiniteElement& fe,
                         const std::array<int,3>& idx, double scale = 1.0);

    //! \brief Compute a laplacian term in a residual vector.
    //! \param[out] EV The element vector to add contribution to
    //! \param[in] fe The finite element to evaluate for
    //! \param[in] dUdX Current solution gradient
    //! \param idx Vector block indices
    //! \param[in] scale Scaling factor for contribution
    //! \param[in] stress Whether to add extra stress formulation terms
    static void Laplacian(Vectors& EV, const FiniteElement& fe,
                          const Tensor& dUdX,
                          const std::array<int,3>& idx, double scale = 1.0,
                          bool stress = false);
  };

  //! \brief Add the full Piola operator to the blocks.
  //! \param EM Vector of block matrices
  //! \param fe Finite element information
  //! \param idx Vector block indices
  //! \param A Piola operator to add
  static void Copy(Matrices& EM,
                   const FiniteElement& fe,
                   const std::array<std::array<int,3>,3>& idx,
                   const Matrix& A);

  //! \brief Add a coupling block of the velocity rows to the blocks.
  //! \param EM Vector of block matrices
  //! \param fe Finite element information
  //! \param idx Block indices of the velocity components
  //! \param A Block with the rows of all the velocity components, the
  //! components one after the other
  static void CopyRows(Matrices& EM,
                       const FiniteElement& fe,
                       const std::array<int,3>& idx,
                       const Matrix& A);

  //! \brief Add a coupling block of the velocity columns to the blocks.
  //! \param EM Vector of block matrices
  //! \param fe Finite element information
  //! \param idx Block indices of the velocity components
  //! \param A Block with the columns of all the velocity components, the
  //! components one after the other
  static void CopyColumns(Matrices& EM,
                          const FiniteElement& fe,
                          const std::array<int,3>& idx,
                          const Matrix& A);

  //! \brief Add the full Piola vector to the blocks.
  //! \param EV Vector of block vectors
  //! \param fe Finite element information
  //! \param idx Vector block indices
  //! \param V Piola vector to add
  static void Copy(Vectors& EV,
                   const FiniteElement& fe,
                   const std::array<int,3>& idx,
                   const RealArray& V);

  //! \brief Returns the projection onto the tangent plane of a boundary.
  //! \param[in] normal Outward unit normal of the boundary
  //! \param[in] nsd Number of spatial dimensions
  static Matrix TangentialProjection(const Vec3& normal, size_t nsd);

  //! \brief Forms the tangential jump of the mapped basis over an interface.
  //! \param[out] jump The jump, one row per spatial direction and one column
  //! per basis function of the two sides together
  //! \param[in] fe1 Element data on one side of the interface
  //! \param[in] fe2 Element data on the other side of it
  //! \param[in] normal Interface normal, out of the side \a fe1 is on
  static void InterfaceJump(Matrix& jump,
                            const MxFiniteElement& fe1,
                            const MxFiniteElement& fe2,
                            const Vec3& normal);

  //! \brief Forms the tangential mean of the mapped basis over an interface.
  //! \param[out] mean The mean, laid out as the jump is
  //! \param[in] fe1 Element data on one side of the interface
  //! \param[in] fe2 Element data on the other side of it
  //! \param[in] normal Interface normal, out of the side \a fe1 is on
  static void InterfaceMean(Matrix& mean,
                            const MxFiniteElement& fe1,
                            const MxFiniteElement& fe2,
                            const Vec3& normal);
};

#endif
