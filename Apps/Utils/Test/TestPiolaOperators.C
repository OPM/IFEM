//==============================================================================
//!
//! \file TestPiolaOperators.C
//!
//! \date Sep 17 2026
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for various discrete Piola-mapped operators.
//!
//==============================================================================

#include "PiolaOperators.h"
#include "FiniteElement.h"
#include "Tensor.h"
#include "Vec3.h"

#include "Catch2Support.h"


/*!
  A finite element with a Piola mapped basis whose values and derivatives are
  arbitrary but fixed. Nothing here has to be a real mapping of a real basis:
  the tests below check that the residual operators are the weak operators
  applied to a coefficient vector, which is an algebraic identity that has to
  hold whatever the two matrices contain. The numbers are deliberately without
  structure, since a real mapping is only as general as its geometry, and an
  affine one gives a dPdX which is rank one in its component and derivative
  indices, hiding a swap of those two.
*/

class PiolaFiniteElement : public MxFiniteElement
{
public:
  PiolaFiniteElement() : MxFiniteElement({3,3,2})
  {
    detJxW = 0.75;

    // The geometry basis gradient is only read for its number of columns,
    // which is the number of space dimensions
    this->grad(1).resize(3,2);
    this->grad(2).resize(3,2);
    this->grad(3).resize(2,2);
    for (size_t b = 1; b <= 3; ++b)
      for (size_t i = 1; i <= this->basis(b).size(); ++i)
        this->basis(b)(i) = 0.5 + 0.25*i + 0.125*b;

    P_contra.N.resize(2,6);
    P_contra.dNdX.resize(4,6);
    for (size_t j = 1; j <= 6; ++j) {
      for (size_t k = 1; k <= 2; ++k)
        P_contra.N(k,j) = 0.3 + 0.7*j - 1.1*k + 0.05*j*k;
      for (size_t r = 1; r <= 4; ++r)
        P_contra.dNdX(r,j) = 1.0 - 0.3*j + 0.9*r - 0.11*j*r;
    }
  }

  //! \brief The coefficients of an arbitrary field in this basis.
  static Vector coefficients()
  {
    Vector c(6);
    for (size_t i = 1; i <= 6; ++i)
      c(i) = 0.4*i - 0.15*i*i + 1.0;
    return c;
  }

  //! \brief The gradient of that field, as velocityGradient forms it.
  Tensor gradient() const
  {
    Matrix dV;
    dV.multiplyMat(P_contra.dNdX, coefficients());
    Tensor grad(2);
    grad = dV;
    return grad;
  }

  //! \brief The value of that field.
  Vec3 value() const
  {
    Vector u;
    P_contra.N.multiply(coefficients(), u);
    return Vec3(u(1), u(2));
  }
};


namespace {

//! \brief Block indices, one per velocity basis, laid out as PiolaOperators
//! expects for the diagonal and the vector blocks.
const std::array<std::array<int,3>,3> matIdx {{{0,2,0},{3,1,0},{0,0,0}}};
const std::array<int,3> vecIdx {0,1,0};

//! \brief Applies the assembled matrices to a coefficient vector.
Vector applyMats(const Matrices& EM, const Vector& c)
{
  Vector out(6);
  // Basis 1 holds coefficients 1-3 and basis 2 coefficients 4-6, so the
  // diagonal blocks take their own three and the off-diagonal ones the others
  const std::array<std::array<int,2>,2> blk {{{0,2},{3,1}}};
  for (size_t bi = 0; bi < 2; ++bi)
    for (size_t bj = 0; bj < 2; ++bj) {
      const Matrix& A = EM[blk[bi][bj]];
      for (size_t i = 1; i <= 3; ++i)
        for (size_t j = 1; j <= 3; ++j)
          out(3*bi+i) += A(i,j) * c(3*bj+j);
    }
  return out;
}

//! \brief Joins the two velocity residual blocks into one vector.
Vector join(const Vectors& EV)
{
  Vector out(6);
  for (size_t b = 0; b < 2; ++b)
    for (size_t i = 1; i <= 3; ++i)
      out(3*b+i) = EV[b](i);
  return out;
}

Matrices emptyMats()
{
  Matrices EM(4);
  for (Matrix& A : EM) A.resize(3,3);
  return EM;
}

Vectors emptyVecs()
{
  Vectors EV(2);
  for (Vector& v : EV) v.resize(3);
  return EV;
}

//! \brief The convective residual for a given set of coefficients.
Vector convectionResidual(const PiolaFiniteElement& fe, const Vector& c,
                          WeakOperators::ConvectionForm form)
{
  Vector u;
  fe.P_contra.N.multiply(c, u);
  const Vec3 U(u(1), u(2));

  Matrix dV;
  dV.multiplyMat(fe.P_contra.dNdX, c);
  Tensor dUdX(2);
  dUdX = dV;

  Vectors EV = emptyVecs();
  PiolaOperators::Residual::Convection(EV, fe, U, dUdX, U, vecIdx, 1.0, form);
  return join(EV);
}

}


namespace {

//! \brief The three forms of the convective term.
const auto convectionForms = []()
{
  return GENERATE(WeakOperators::CONVECTIVE,
                  WeakOperators::CONSERVATIVE,
                  WeakOperators::SKEWSYMMETRIC);
};

}


TEST_CASE("TestPiolaOperators.AdvectionIsTheTangentOfConvection")
{
  // The residual of a convective term is the advection matrix, built with the
  // same advecting field, applied to the coefficients of the advected one.
  // This holds for each of the three forms, the conservative one being the
  // negated transpose of the convective one and the skew symmetric one their
  // mean, on both sides of the identity.
  const WeakOperators::ConvectionForm form = convectionForms();

  const PiolaFiniteElement fe;
  const Vector c = PiolaFiniteElement::coefficients();
  const Vec3 U = fe.value();
  const Tensor dUdX = fe.gradient();

  Matrices EM = emptyMats();
  PiolaOperators::Weak::Advection(EM, fe, U, matIdx, 1.0, form);

  Vectors EV = emptyVecs();
  PiolaOperators::Residual::Convection(EV, fe, U, dUdX, U, vecIdx, 1.0, form);

  const Vector Au = applyMats(EM, c);
  const Vector r = join(EV);
  for (size_t i = 1; i <= 6; ++i)
    REQUIRE_THAT(r(i), WithinAbs(-Au(i), 1.0e-10));
}


TEST_CASE("TestPiolaOperators.LaplacianResidualMatchesItsMatrix")
{
  // Both forms of the viscous term: the plain gradient product, and the stress
  // formulation which adds the transposed one to make up 2*eps(u):eps(v)
  const bool stress = GENERATE(false, true);

  const PiolaFiniteElement fe;
  const Vector c = PiolaFiniteElement::coefficients();
  const Tensor dUdX = fe.gradient();

  Matrices EM = emptyMats();
  PiolaOperators::Weak::Laplacian(EM, fe, matIdx, 1.0, stress);

  Vectors EV = emptyVecs();
  PiolaOperators::Residual::Laplacian(EV, fe, dUdX, vecIdx, 1.0, stress);

  const Vector Au = applyMats(EM, c);
  const Vector r = join(EV);
  for (size_t i = 1; i <= 6; ++i)
    REQUIRE_THAT(r(i), WithinAbs(-Au(i), 1.0e-10));
}


TEST_CASE("TestPiolaOperators.ConvectionIsTheTangentOfItsResidual")
{
  // The weak convection operator is the Newton tangent of the convective
  // residual, so differencing the residual has to reproduce it. The residual
  // is quadratic in the coefficients, which makes a central difference exact
  // up to round-off, hence the tight tolerance.
  const WeakOperators::ConvectionForm form = convectionForms();

  const PiolaFiniteElement fe;
  const Vector c = PiolaFiniteElement::coefficients();
  const Vec3 U = fe.value();
  const Tensor dUdX = fe.gradient();

  Matrices EM = emptyMats();
  PiolaOperators::Weak::Convection(EM, fe, U, dUdX, matIdx, 1.0, form);

  const double h = 1.0e-3;
  for (size_t j = 1; j <= 6; ++j) {
    Vector cp(c), cm(c);
    cp(j) += h;
    cm(j) -= h;
    const Vector rp = convectionResidual(fe, cp, form);
    const Vector rm = convectionResidual(fe, cm, form);

    // Column j of the tangent, which the residual carries with a minus sign
    Vector col(6);
    for (size_t i = 1; i <= 6; ++i)
      col(i) = -(rp(i) - rm(i)) / (2.0*h);

    Vector e(6);
    e(j) = 1.0;
    const Vector Ae = applyMats(EM, e);
    for (size_t i = 1; i <= 6; ++i)
      REQUIRE_THAT(Ae(i), WithinAbs(col(i), 1.0e-7));
  }
}


TEST_CASE("TestPiolaOperators.LaplacianCoeffWithTheIdentityIsTheLaplacian")
{
  const PiolaFiniteElement fe;
  const size_t nsd = fe.dNdX.cols();

  // The identity tensor contracts the two Piola gradients as they are, so
  // the term is the plain laplacian and is checked against it rather than
  // against numbers of its own
  Matrix K(nsd,nsd);
  for (size_t i = 1; i <= nsd; ++i)
    K(i,i) = 1.0;

  Matrices EM = emptyMats();
  PiolaOperators::Weak::LaplacianCoeff(EM, K, fe, matIdx, 2.0);

  Matrices EM_ref = emptyMats();
  PiolaOperators::Weak::Laplacian(EM_ref, fe, matIdx, 2.0, false);

  const Vector c = PiolaFiniteElement::coefficients();
  const Vector Au = applyMats(EM, c);
  const Vector Au_ref = applyMats(EM_ref, c);
  for (size_t i = 1; i <= 6; ++i)
    REQUIRE_THAT(Au(i), WithinAbs(Au_ref(i), 1.0e-10));

  // An anisotropic tensor is checked against the contraction written out by
  // hand, which is the only way to catch the two indices of a gradient row
  // being taken the wrong way round: the identity is blind to that, and so
  // is any check which only asks that the answer moved.
  K(1,2) = 0.5;
  K(2,1) = 0.25;
  Matrices EM_aniso = emptyMats();
  PiolaOperators::Weak::LaplacianCoeff(EM_aniso, K, fe, matIdx, 2.0);

  // Row (d-1)*nsd+c of the Piola gradient holds the derivative of component
  // c along direction d, so the term is sum_c sum_{d,e} K(d,e) g(e,c) g(d,c)
  const Matrix& G = fe.P_contra.dNdX;
  const size_t n = G.cols();
  Matrix ref(n,n);
  for (size_t cc = 1; cc <= nsd; ++cc)
    for (size_t d = 1; d <= nsd; ++d)
      for (size_t e = 1; e <= nsd; ++e)
        if (K(d,e) != 0.0)
          for (size_t i = 1; i <= n; ++i)
            for (size_t j = 1; j <= n; ++j)
              ref(i,j) += 2.0 * fe.detJxW * K(d,e) *
                          G((d-1)*nsd + cc, i) * G((e-1)*nsd + cc, j);

  const Vector Au_aniso = applyMats(EM_aniso, c);
  Vector ref_u(n);
  ref.multiply(c, ref_u);
  for (size_t i = 1; i <= 6; ++i)
    REQUIRE_THAT(Au_aniso(i), WithinAbs(ref_u(i), 1.0e-10));
}


TEST_CASE("TestPiolaOperators.CopyRowsAndColumns")
{
  // Velocity bases of different sizes, so that each component block has to
  // start at its own offset, and a field on another basis with 4 functions
  const size_t nsd = GENERATE(2, 3);
  const std::vector<size_t> sizes = nsd == 2 ? std::vector<size_t>{2,3,1}
                                             : std::vector<size_t>{2,3,4,1};
  MxFiniteElement fe(sizes);
  fe.dNdX.resize(sizes.front(),nsd);
  const size_t nv = nsd == 2 ? 5 : 9;
  const size_t nf = 4;
  // The blocks of the components in reverse order of the components
  const std::array<int,3> idx = nsd == 2 ? std::array<int,3>{1,0,0}
                                         : std::array<int,3>{2,1,0};

  // Distinct entries, and blocks already holding a value to be added to
  auto entry = [](size_t i, size_t j) { return 100.0*i + j; };
  auto blocks = [nsd,&sizes](size_t nr, size_t nc, bool rows)
  {
    Matrices EM(nsd);
    for (size_t b = 1; b <= nsd; ++b) {
      EM[nsd-b].resize(rows ? sizes[b-1] : nr, rows ? nc : sizes[b-1]);
      EM[nsd-b].fill(0.5);
    }
    return EM;
  };

  SECTION("Rows") {
    Matrix A(nv,nf);
    for (size_t i = 1; i <= nv; ++i)
      for (size_t j = 1; j <= nf; ++j)
        A(i,j) = entry(i,j);
    Matrices EM = blocks(0,nf,true);
    PiolaOperators::CopyRows(EM, fe, idx, A);
    size_t ofs = 0;
    for (size_t b = 1; b <= nsd; ++b) {
      const Matrix& B = EM[idx[b-1]];
      REQUIRE(B.rows() == sizes[b-1]);
      REQUIRE(B.cols() == nf);
      for (size_t i = 1; i <= B.rows(); ++i)
        for (size_t j = 1; j <= nf; ++j)
          CHECK(B(i,j) == 0.5 + entry(ofs+i,j));
      ofs += sizes[b-1];
    }
  }

  SECTION("Columns") {
    Matrix A(nf,nv);
    for (size_t i = 1; i <= nf; ++i)
      for (size_t j = 1; j <= nv; ++j)
        A(i,j) = entry(i,j);
    Matrices EM = blocks(nf,0,false);
    PiolaOperators::CopyColumns(EM, fe, idx, A);
    size_t ofs = 0;
    for (size_t b = 1; b <= nsd; ++b) {
      const Matrix& B = EM[idx[b-1]];
      REQUIRE(B.rows() == nf);
      REQUIRE(B.cols() == sizes[b-1]);
      for (size_t i = 1; i <= nf; ++i)
        for (size_t j = 1; j <= B.cols(); ++j)
          CHECK(B(i,j) == 0.5 + entry(i,ofs+j));
      ofs += sizes[b-1];
    }
  }
}
