// $Id$
//==============================================================================
//!
//! \file FiniteElement.h
//!
//! \date Mar 30 2011
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Finite element quantities at an integration point.
//!
//==============================================================================

#ifndef _FINITE_ELEMENT_H
#define _FINITE_ELEMENT_H

#include "BasisFunctionVals.h"
#include "ItgPoint.h"
#include "MatVec.h"
#include "Vec3.h"
#include "Tensor.h"


/*!
  \brief Class representing a finite element.
*/

class FiniteElement : public ItgPoint
{
public:
  //! \brief Default constructor.
  explicit FiniteElement(size_t n = 0, size_t i = 0);

  //! \brief Returns the number of bases.
  virtual size_t getNoBasis() const { return 1; }

  //! \brief Returns a const reference to the basis function values.
  virtual const Vector& basis(char) const { return N; }
  //! \brief Returns a reference to the basis function values.
  virtual Vector& basis(char) { return N; }

  //! \brief Returns a const reference to the basis function derivatives.
  virtual const Matrix& grad(char) const { return dNdX; }
  //! \brief Returns a const reference to the basis function 2nd-derivatives.
  virtual const Matrix3D& hess(char) const { return d2NdX2; }
  //! \brief Returns a const reference to the basis function 3nd-derivatives.
  virtual const Matrix4D& hess2(char) const { return d3NdX3; }

  //! \brief Sets up the Jacobian matrix of the coordinate mapping.
  //! \param[out] Jac The inverse of the Jacobian matrix
  //! \param[in] Xnod Matrix of element nodal coordinates
  //! \param[in] dNdu Basis function derivatives
  bool Jacobian(Matrix& Jac, const Matrix& Xnod, const Matrix& dNdu);

protected:
  //! \brief Returns a reference to the basis function derivatives.
  virtual Matrix& grad(char) { return dNdX; }
  //! \brief Returns a reference to the basis function 2nd-derivatives.
  virtual Matrix3D& hess(char) { return d2NdX2; }

  //! \brief Writes the finite element object to the given output stream.
  virtual std::ostream& write(std::ostream& os) const;

  //! \brief Global output stream operator.
  friend std::ostream& operator<<(std::ostream& os, const FiniteElement& fe)
  {
    return fe.write(os);
  }

public:
  // Gauss point quantities
  double   detJxW; //!< Weighted determinant of the coordinate mapping
  Vector     N;    //!< Basis function values
  Matrix    dNdX;  //!< First derivatives (gradient) of the basis functions
  Matrix3D d2NdX2; //!< Second derivatives of the basis functions
  Matrix4D d3NdX3; //!< Third derivatives of the basis functions
  Matrix     G;    //!< Covariant basis / Matrix used for stabilized methods
  Matrix     H;    //!< Hessian

  //! \brief Piola-mapped basis function values and derivatives.
  struct PiolaBasis
  {
    //! \brief Matrix holding the Piola-mapped basis function values.
    //! \details The column index \a i is cumulative, e.g., if
    //! N1 is the number of functions in basis 1 and
    //! N2 is the number of functions in basis 2, then
    //! 1 &le; \a i &le; N1 for the first basis and
    //! N1+1 &le; \a i &le; N1+N2 for the second basis.
    //! This matrix is therefore of dimension 2&times;(N1+N2).
    Matrix N;

    //! \brief Matrix holding the Piola-mapped basis function derivatives.
    //! \details The column index is cumulative as for \a N.
    //! In 2D the matrix is of dimension 4&times;(N1+N2),
    //! where the two first rows are the X-derivatives
    //! and the two last rows are the Y-derivatives.
    Matrix dNdX;

    //! \brief Matrix holding the Piola-mapped second derivatives.
    //! \details The column index is cumulative as for \a N, and row
    //! ((\a a-1)*nsd + \a b-1)*nsd + \a j holds the second derivative of
    //! component \a j w.r.t. X_a and X_b. In 2D the matrix is therefore of
    //! dimension 8&times;(N1+N2). It is filled by piolaHessian().
    Matrix d2NdX2;
  };

  PiolaBasis P_contra; //!< Contravariant (div-conforming) Piola mapping
  PiolaBasis P_co;     //!< Covariant (curl-conforming) Piola mapping

  // Element quantities
  short int           p;    //!< Polynomial order of the basis in u-direction
  short int           q;    //!< Polynomial order of the basis in v-direction
  short int           r;    //!< Polynomial order of the basis in r-direction
  double              age;  //!< Time since birth of this element
  double              h;    //!< Characteristic element size/diameter
  Vec3Vec             XC;   //!< Array with element corner coordinate vectors
  Vector              Navg; //!< Volume-averaged basis function values
  Matrix              Xn;   //!< Matrix of element nodal coordinates
  Tensor              Te;   //!< Local-to-global element transformation matrix
  std::vector<Tensor> Tn;   //!< Array of element nodal rotation matrices
  Vec3Vec             En;   //!< Array of nodal eccentricity vectors
};


/*!
  \brief Class representing a mixed finite element.
*/

class MxFiniteElement : public FiniteElement
{
public:
  //! \brief The constructor initializes the size of each basis.
  explicit MxFiniteElement(const std::vector<size_t>& n, size_t ip = 0);

  //! \brief Returns the number of bases.
  size_t getNoBasis() const override { return 1+M.size(); }

  //! \brief Returns a const reference to the basis function values.
  const Vector& basis(char b) const override { return b < 2 ? N : M[b-2]; }
  //! \brief Returns a reference to the basis function values.
  Vector& basis(char b) override { return b < 2 ? N : M[b-2]; }

  //! \brief Returns a const reference to the basis function derivatives.
  const Matrix& grad(char b) const override { return b < 2 ? dNdX : dMdX[b-2]; }
  //! \brief Returns a const reference to the basis function 2nd-derivatives.
  const Matrix3D& hess(char b) const override { return b < 2 ? d2NdX2 : d2MdX2[b-2]; }
  //! \brief Returns a const reference to the basis function 3rd-derivatives.
  const Matrix4D& hess2(char b) const override { return b < 2 ? d3NdX3 : d3MdX3[b-2]; }

  //! \brief Sets up the Jacobian matrix of the coordinate mapping.
  //! \param[out] Jac The inverse of the Jacobian matrix
  //! \param[in] Xnod Matrix of element nodal coordinates
  //! \param[in] gBasis 1-based index of basis representing the geometry
  //! \param[in] bfs Basis function values and derivatives
  bool Jacobian(Matrix& Jac, const Matrix& Xnod,
                unsigned short int gBasis, const BasisValuesPtrs& bfs);

  //! \brief Sets up the Jacobian matrix of the coordinate mapping on a boundary.
  //! \param[out] Jac The inverse of the Jacobian matrix
  //! \param[out] n Outward-directed unit normal vector on the boundary
  //! \param[in] Xnod Matrix of element nodal coordinates
  //! \param[in] gBasis 1-based index of basis representing the geometry
  //! \param[in] bfs Derivatives of basis functions
  //! \param[in] t1 First parametric tangent direction of the boundary
  //! \param[in] t2 Second parametric tangent direction of the boundary
  //! \param[in] nBasis Number of basis functions
  //! \param[in] Xnod2 Matrix of element nodal coordinates for neighbor element
  //! \return Determinant of the geometry mapping Jacobian, negative on error.
  double Jacobian(Matrix& Jac, Vec3& n, const Matrix& Xnod,
                  unsigned short int gBasis, const BasisValuesPtrs& bfs,
                  size_t t1, size_t t2, size_t nBasis = 0,
                  const Matrix* Xnod2 = nullptr);

  //! \brief Sets up the Hessian matrix of the coordinate mapping.
  //! \param[out] Hess The Hessian matrix
  //! \param[in] Jac The inverse of the Jacobian matrix
  //! \param[in] Xnod Matrix of element nodal coordinates
  //! \param[in] gBasis 1-based index of basis representing the geometry
  //! \param[in] bfs Basis function derivatives
  bool Hessian(Matrix3D& Hess, const Matrix& Jac, const Matrix& Xnod,
               unsigned short int gBasis, const BasisValuesPtrs& bfs);

  //! \brief Calculates the Piola basis functions and their derivatives.
  //! \param[in] Ji Inverse jacobian of the geometry mapping
  //! \param[in] Xnod Matrix of element nodal coordinates
  //! \param[in] bfs Derivatives of basis functions
  //! \param[in] contravariant If \e true, calculate the contravariant mapping
  //! \param[in] covariant If \e true, calculate the covariant mapping
  void piolaMapping(const Matrix& Ji,
                    const Matrix& Xnod, const BasisValuesPtrs& bfs,
                    bool contravariant = true, bool covariant = false);

  //! \brief Calculates the second derivatives of the Piola basis functions.
  //! \param[in] Ji Inverse jacobian of the geometry mapping
  //! \param[in] Xnod Matrix of element nodal coordinates
  //! \param[in] bfs Derivatives of basis functions, the second ones of the
  //! mapped bases and up to the third ones of the geometry basis, the last
  //! \param[in] contravariant If \e true, calculate the contravariant mapping
  //! \param[in] covariant If \e true, calculate the covariant mapping
  //! \return \e false if derivatives are missing in \a bfs
  bool piolaHessian(const Matrix& Ji,
                    const Matrix& Xnod, const BasisValuesPtrs& bfs,
                    bool contravariant = true, bool covariant = false);

  //! \brief Calculates the contravariant Piola basis functions.
  //! \param[in] detJ Determinant of Jacobian of the geometry mapping
  //! \param[in] J The Jacobian of the geometry mapping
  void piolaBasis(const double detJ, const Matrix& J);

  //! \brief Calculates the covariant Piola basis functions.
  //! \param[in] Ji Inverse jacobian of the geometry mapping
  void covariantPiolaBasis(const Matrix& Ji);

protected:
  //! \brief Calculates the contravariant Piola derivatives.
  //! \param[in] detJ Determinant of Jacobian of the geometry mapping
  //! \param[in] J Jacobian of the geometry mapping
  //! \param[in] Ji Inverse jacobian of the geometry mapping
  //! \param[in] H Hessian of the geometry mapping
  //! \param[in] bfs Derivatives of basis functions
  void piolaGradient(const double detJ, const Matrix& J, const Matrix& Ji,
                     const Matrix3D& H, const BasisValuesPtrs& bfs);

  //! \brief Calculates the covariant Piola derivatives.
  //! \param[in] Ji Inverse jacobian of the geometry mapping
  //! \param[in] H Hessian of the geometry mapping
  //! \param[in] bfs Derivatives of basis functions
  void covariantPiolaGradient(const Matrix& Ji, const Matrix3D& H,
                              const BasisValuesPtrs& bfs);

  //! \brief Returns a reference to the basis function derivatives.
  Matrix& grad(char b) override { return b < 2 ? dNdX : dMdX[b-2]; }
  //! \brief Returns a reference to the basis function 2nd-derivatives.
  Matrix3D& hess(char b) override { return b < 2 ? d2NdX2 : d2MdX2[b-2]; }

  //! \brief Writes the finite element object to the given output stream.
  std::ostream& write(std::ostream& os) const override;

private:
  std::vector<Vector>     M;    //!< Basis function values
  std::vector<Matrix>    dMdX;  //!< First derivatives of the basis functions
  std::vector<Matrix3D> d2MdX2; //!< Second derivatives of the basis functions
  std::vector<Matrix4D> d3MdX3; //!< Third derivatives of the basis functions
};

#endif
