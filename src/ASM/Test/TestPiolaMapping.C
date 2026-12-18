//==============================================================================
//!
//! \file TestPiolaMapping.C
//!
//! \date Aug 11 2023
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for utilities for Piola mapping transformations.
//!
//==============================================================================

#include "ASMs2D.h"
#include "ASMmxBase.h"
#include "ASMs2Dmx.h"
#include "ASMs3D.h"
#include "ASMs3Dmx.h"
#include "CoordinateMapping.h"
#include "FiniteElement.h"
#include "GlobalIntegral.h"
#include "IntegrandBase.h"
#include "SplineUtils.h"
#include "TimeDomain.h"
#include "Vec3.h"
#ifdef HAS_LRSPLINE
#include "LR/ASMu2Dmx.h"
#include "LR/ASMu3Dmx.h"
#endif

#include "GoTools/geometry/ObjectHeader.h"
#include "GoTools/geometry/SplineSurface.h"
#include "GoTools/trivariate/SplineVolume.h"

#include "Catch2Support.h"

#include <array>
#include <functional>
#include <sstream>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;


namespace utl
{
  std::vector<matrix<Real>> jacobianGradient(const matrix<Real>& dudX,
                                             const matrix3d<Real>& d2Xdu2)
  {
    std::vector<matrix<Real>> dJ;
    utl::JacobianGradient(dudX,d2Xdu2,dJ);
    return dJ;
  }

  utl::vector<Real> determinantGradient(const matrix<Real>& J,
                                        const matrix<Real>& Ji,
                                        const matrix3d<Real>& H)
  {
    utl::vector<Real> dJ;
    utl::detJacGradient(J,Ji,H,dJ);
    return dJ;
  }
}


static const char* spline2D = R"(200 1 0 0
2 0
3 3
0 0 0 1 1 1
3 3
0 0 0 1 1 1
0 0
2 -0.5
4 -1
-0.5 2.5
2.25 1.75
5 1
-1 5
2.5 4
6 3
)";

static const char* spline2D_basis = R"(200 1 0 0
2 0
4 4
0 0 0 0 1 1 1 1
4 4
0 0 0 0 1 1 1 1
0 0
0.3333333333333333 0
0.6666666666666666 0
1 0
0 0.3333333333333333
0.333333333333333 0.3333333333333331
0.6666666666666663 0.3333333333333332
0.9999999999999993 0.3333333333333333
0 0.6666666666666666
0.3333333333333332 0.6666666666666663
0.6666666666666669 0.6666666666666667
1 0.6666666666666666
0 1
0.3333333333333333 0.9999999999999993
0.6666666666666666 1
1 1
)";

static const char* spline3D = R"(700 1 0 0
3 0
4 4
0 0 0 0 1 1 1 1
4 4
0 0 0 0 1 1 1 1
4 4
0 0 0 0 1 1 1 1
0 0 0
5.551115123125783e-17 0 5.551115123125783e-17
0.3333333333333331 0 0.3333333333333331
1 0 1
0 0.6666666666666665 0
4.930380657631324e-32 0.6666666666666662 4.930380657631324e-32
0.333333333333333 0.6666666666666664 0.333333333333333
0.9999999999999993 0.6666666666666665 0.9999999999999993
0 1.333333333333333 0
5.551115123125783e-17 1.333333333333333 5.551115123125783e-17
0.3333333333333331 1.333333333333333 0.3333333333333331
1 1.333333333333333 1
0 2 0
5.551115123125783e-17 1.999999999999999 5.551115123125783e-17
0.3333333333333331 2 0.3333333333333331
1 2 1
0 1.110223024625157e-16 0.9999999999999998
4.930380657631324e-32 1.110223024625156e-16 1.000000000000001
0.333333333333333 1.110223024625157e-16 1.333333333333331
0.9999999999999993 1.110223024625157e-16 2
-1.54197642309049e-18 0.6666666666666669 0.9999999999999991
4.440892098500626e-16 0.6666666666666664 1
0.3333333333333321 0.6666666666666671 1.33333333333333
0.9999999999999997 0.6666666666666669 1.999999999999998
0.1111111111111111 1.333333333333331 0.9999999999999999
0.1111111111111104 1.33333333333333 1.000000000000001
0.4444444444444451 1.333333333333331 1.333333333333331
1.11111111111111 1.333333333333331 2
0.3333333333333333 1.999999999999999 0.9999999999999998
0.3333333333333338 1.999999999999998 1.000000000000001
0.666666666666665 1.999999999999999 1.333333333333331
1.333333333333333 1.999999999999999 2
0 -2.220446049250313e-16 2
5.551115123125783e-17 -2.220446049250312e-16 2.000000000000001
0.3333333333333331 -2.220446049250313e-16 2.333333333333332
1 -2.220446049250313e-16 3
3.39234813079909e-17 0.666666666666666 1.999999999999999
-2.590520390792031e-16 0.6666666666666655 2
0.3333333333333339 0.666666666666666 2.333333333333331
0.9999999999999986 0.666666666666666 2.999999999999999
0.2222222222222221 1.333333333333334 2
0.2222222222222228 1.333333333333333 2.000000000000001
0.5555555555555544 1.333333333333334 2.333333333333331
1.222222222222223 1.333333333333334 3.000000000000001
0.6666666666666666 2 2
0.6666666666666652 1.999999999999999 2.000000000000001
1.000000000000001 2 2.333333333333332
1.666666666666666 2 3
0 1 3
5.551115123125783e-17 0.9999999999999993 2.999999999999998
0.3333333333333331 1 3.333333333333334
1 1 4
5.551115123125783e-17 1.666666666666666 2.999999999999998
-3.33066907387547e-16 1.666666666666665 2.999999999999997
0.3333333333333334 1.666666666666665 3.333333333333331
0.9999999999999997 1.666666666666666 3.999999999999997
0.3333333333333331 2.333333333333332 3
0.3333333333333335 2.333333333333331 2.999999999999999
0.6666666666666664 2.333333333333332 3.333333333333334
1.333333333333333 2.333333333333332 4
1 3 3
0.9999999999999997 2.999999999999998 2.999999999999998
1.333333333333333 3 3.333333333333334
2 3 4
)";

static const char* spline3D_basis = R"(700 1 0 0
3 0
4 4
0 0 0 0 1 1 1 1
4 4
0 0 0 0 1 1 1 1
4 4
0 0 0 0 1 1 1 1
0 0 0
0.3333333333333333 0 0
0.6666666666666666 0 0
1 0 0
0 0.3333333333333333 0
0.333333333333333 0.3333333333333331 0
0.6666666666666663 0.3333333333333332 0
0.9999999999999993 0.3333333333333333 0
0 0.6666666666666666 0
0.3333333333333332 0.6666666666666663 0
0.6666666666666669 0.6666666666666667 0
1 0.6666666666666666 0
0 1 0
0.3333333333333333 0.9999999999999993 0
0.6666666666666666 1 0
1 1 0
0 0 0.3333333333333333
0.333333333333333 0 0.3333333333333331
0.6666666666666663 0 0.3333333333333332
0.9999999999999993 0 0.3333333333333333
0 0.333333333333333 0.3333333333333331
0.3333333333333329 0.3333333333333328 0.3333333333333329
0.6666666666666661 0.333333333333333 0.3333333333333331
0.9999999999999988 0.333333333333333 0.3333333333333331
0 0.6666666666666663 0.3333333333333332
0.333333333333333 0.666666666666666 0.333333333333333
0.6666666666666667 0.6666666666666664 0.3333333333333333
0.9999999999999993 0.6666666666666663 0.3333333333333332
0 0.9999999999999993 0.3333333333333333
0.333333333333333 0.9999999999999988 0.3333333333333331
0.6666666666666663 0.9999999999999993 0.3333333333333332
0.9999999999999993 0.9999999999999993 0.3333333333333333
0 0 0.6666666666666666
0.3333333333333332 0 0.6666666666666663
0.6666666666666669 0 0.6666666666666667
1 0 0.6666666666666666
0 0.3333333333333332 0.6666666666666663
0.333333333333333 0.333333333333333 0.666666666666666
0.6666666666666663 0.3333333333333333 0.6666666666666664
0.9999999999999993 0.3333333333333332 0.6666666666666663
0 0.6666666666666669 0.6666666666666667
0.3333333333333333 0.6666666666666664 0.6666666666666663
0.6666666666666666 0.6666666666666671 0.6666666666666666
1 0.6666666666666669 0.6666666666666667
0 1 0.6666666666666666
0.3333333333333332 0.9999999999999993 0.6666666666666663
0.6666666666666669 1 0.6666666666666667
1 1 0.6666666666666666
0 0 1
0.3333333333333333 0 0.9999999999999993
0.6666666666666666 0 1
1 0 1
0 0.3333333333333333 0.9999999999999993
0.333333333333333 0.3333333333333331 0.9999999999999988
0.6666666666666663 0.3333333333333332 0.9999999999999993
0.9999999999999993 0.3333333333333333 0.9999999999999993
0 0.6666666666666666 1
0.3333333333333332 0.6666666666666663 0.9999999999999993
0.6666666666666669 0.6666666666666667 1
1 0.6666666666666666 1
0 1 1
0.3333333333333333 0.9999999999999993 0.9999999999999993
0.6666666666666666 1 1
1 1 1
)";


TEST_CASE("TestPiolaMapping.Basis2D")
{
  ASMs2D p;
  std::stringstream g2(spline2D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs2Dmx b(2, {1,1,1});
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline2D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  constexpr double u = 0.1;
  constexpr double v = 0.1;

  Vector N;
  Matrix X, dNdu;
  Matrix J, Ji, dNdX;
  p.extractBasis(u, v, N, dNdu);
  p.getElementCoordinates(X, 1);
  double detJ = utl::Jacobian(Ji, dNdX, X, dNdu, true);
  J.multiply(X,dNdu); // J = X * dNdu

  Go::BasisPtsSf spline1, spline2;
  b.getBasis(1)->computeBasis(u,v,spline1);
  b.getBasis(2)->computeBasis(u,v,spline2);
  MxFiniteElement fe({spline1.basisValues.size(),
                      spline2.basisValues.size()});
  fe.basis(1) = spline1.basisValues;
  fe.basis(2) = spline2.basisValues;
  const auto q = std::array<std::function<double(double)>,3> {
      [](double x) { return (1.0 - x) * (1.0 - x); },
      [](double x) { return 2.0 * x * (1.0 - x); },
      [](double x) { return x * x; },
  };

  const auto c = std::array<std::function<double(double)>,4> {
    [](double x) { return (1.0 - x) * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * x * (1.0 - x); },
    [](double x) { return x * x * x; },
  };

  fe.piolaBasis(detJ, J);

  size_t k = 1;
  for (size_t j = 0; j < 3; ++j)
    for (size_t i = 0; i < 4; ++i, ++k) {
      REQUIRE_THAT(fe.P_contra.N(1,k), WithinRel((3.0*v + 4.0) * c[i](u) * q[j](v) / detJ));
      REQUIRE_THAT(fe.P_contra.N(2,k), WithinRel(   (-v - 1.0) * c[i](u) * q[j](v) / detJ));
    }

  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 3; ++i, ++k) {
      REQUIRE_THAT(fe.P_contra.N(1,k), WithinRel((3.0*v - 1.0) * q[i](u) * c[j](v) / detJ));
      REQUIRE_THAT(fe.P_contra.N(2,k),  WithinRel(  (-u + 5.0) * q[i](u) * c[j](v) / detJ));
    }
}


TEST_CASE("TestPiolaMapping.Gradient2D")
{
  ASMs2D p;
  std::stringstream g2(spline2D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs2Dmx b(2, {1,1,1});
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline2D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  constexpr double u = 0.1;
  constexpr double v = 0.1;

  BasisValues bfs(3);

  Go::BasisDerivsSf spline1, spline2;
  b.getBasis(1)->computeBasis(u,v,spline1);
  b.getBasis(2)->computeBasis(u,v,spline2);
  MxFiniteElement fe({spline1.basisValues.size(), spline2.basisValues.size()});
  SplineUtils::extractBasis(spline1, fe.basis(1), bfs[0].dNdu);
  SplineUtils::extractBasis(spline2, fe.basis(2), bfs[1].dNdu);

  Matrix X, J, Ji, dNdX;
  p.extractBasis(u, v, bfs.back().N, bfs.back().dNdu, bfs.back().d2Ndu2);
  p.getElementCoordinates(X, 1);
  double detJ = fe.detJxW = utl::Jacobian(Ji, dNdX, X, bfs.back().dNdu, true);
  J.multiply(X,bfs.back().dNdu); // J = X * dNdu
  Matrix3D H;
  H.multiply(X,bfs.back().d2Ndu2);

  const auto q = std::array<std::function<double(double)>,3> {
      [](double x) { return (1.0 - x) * (1.0 - x); },
      [](double x) { return 2.0 * x * (1.0 - x); },
      [](double x) { return x * x; },
  };

  const auto qd = std::array<std::function<double(double)>,3> {
      [](double x) { return -2.0 * (1.0 - x); },
      [](double x) { return 2.0 - 4.0 * x; },
      [](double x) { return 2.0 * x; },
  };

  const auto c = std::array<std::function<double(double)>,4> {
    [](double x) { return (1.0 - x) * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * x * (1.0 - x); },
    [](double x) { return x * x * x; },
  };

  const auto cd = std::array<std::function<double(double)>,4> {
    [](double x) { return -3.0 * (1.0 - x) * (1.0 - x); },
    [](double x) { return 9.0 * x * x - 12.0 * x + 3.0; },
    [](double x) { return 3.0 * (2.0 - 3.0 * x) * x; },
    [](double x) { return 3.0 * x * x; },
  };

  fe.piolaMapping(Ji, X, bfs);
  std::vector<Real> det = utl::determinantGradient(J, Ji, H);
  Matrices dJdX = utl::jacobianGradient(Ji, H);

  size_t k = 1;
  for (size_t j = 0; j < 3; ++j)
    for (size_t i = 0; i < 4; ++i, ++k)
      for (size_t d1 = 1; d1 <= 2; ++d1)
        for (size_t d2 = 1; d2 <= 2; ++d2)
              REQUIRE_THAT(fe.P_contra.dNdX((d1 + 2 * (d2 - 1)),k),
                           WithinRel((-det[d2-1] / (detJ * detJ) * J(d1,1) +
                           dJdX[d2-1](d1,1) / detJ) * c[i](u)*q[j](v) +
                           J(d1,1) * (cd[i](u) * q[j](v) * Ji(1,d2) +
                                      c[i](u) * qd[j](v) * Ji(2,d2)) / detJ));

  for (size_t j = 0; j < 4; ++j)
    for (size_t i = 0; i < 3; ++i, ++k)
      for (size_t d1 = 1; d1 <= 2; ++d1)
        for (size_t d2 = 1; d2 <= 2; ++d2)
              REQUIRE_THAT(fe.P_contra.dNdX(d1 + 2 * (d2 - 1),k),
                          WithinRel((-det[d2-1] / (detJ * detJ) * J(d1,2) +
                          dJdX[d2-1](d1,2) / detJ) * q[i](u) * c[j](v) +
                          J(d1,2) * (qd[i](u) * c[j](v) * Ji(1,d2) +
                                     q[i](u) * cd[j](v) * Ji(2,d2)) / detJ));
}


TEST_CASE("TestPiolaMapping.GradJ2D")
{
  ASMs2D p;
  std::stringstream g2(spline2D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  Vec3 Xp;
  double u = 0.1;
  double v = 0.1;
  SplineUtils::point(Xp, u, v, p.getBasis());
  REQUIRE_THAT(Xp[0],  WithinRel(3.0*u*v + 4.0*u - v));
  REQUIRE_THAT(Xp[1], WithinRel(-1.0*u*v - u + 5.0 * v));

  Vector N;
  Matrix X, dNdu;
  Matrix J, Ji, dNdX;
  Matrix3D d2Ndu2, H;
  p.extractBasis(u, v, N, dNdu, d2Ndu2);
  p.getElementCoordinates(X, 1);
  double detJ = utl::Jacobian(Ji, dNdX, X, dNdu, true);
  H.multiply(X,d2Ndu2);
  J.multiply(X,dNdu); // J = X * dNdu

  REQUIRE_THAT(detJ, WithinRel(-3.0*u*v - 4.0*u + 3.0*v*v + 17*v + 19));

  REQUIRE_THAT(J(1,1), WithinRel(3.0*v + 4.0));
  REQUIRE_THAT(J(1,2), WithinRel(3.0*v - 1.0));
  REQUIRE_THAT(J(2,1), WithinRel(-v - 1.0));
  REQUIRE_THAT(J(2,2), WithinRel(-u + 5.0));

  REQUIRE_THAT(Ji(1,1), WithinRel(J(2,2) / detJ));
  REQUIRE_THAT(Ji(1,2), WithinRel(-J(1,2) / detJ));
  REQUIRE_THAT(Ji(2,1), WithinRel(-J(2,1) / detJ));
  REQUIRE_THAT(Ji(2,2), WithinRel(J(1,1) / detJ));

  REQUIRE_THAT(H(1,1,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(1,1,2), WithinRel(3.0));
  REQUIRE_THAT(H(1,2,1), WithinRel(3.0));
  REQUIRE_THAT(H(1,2,2), WithinAbs(0.0, 1e-13));

  REQUIRE_THAT(H(2,1,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,1,2), WithinRel(-1.0));
  REQUIRE_THAT(H(2,2,1), WithinRel(-1.0));
  REQUIRE_THAT(H(2,2,2), WithinAbs(0.0, 1e-13));

  Matrices dJdX = utl::jacobianGradient(Ji, H);

  REQUIRE_THAT(dJdX[0](1,1), WithinRel(H(1,1,1)*Ji(1,1) + H(1,1,2)*Ji(2,1)));
  REQUIRE_THAT(dJdX[0](1,2), WithinRel(H(1,1,2)*Ji(1,1) + H(1,2,2)*Ji(2,1)));
  REQUIRE_THAT(dJdX[0](2,1), WithinRel(H(2,1,1)*Ji(1,1) + H(2,1,2)*Ji(2,1)));
  REQUIRE_THAT(dJdX[0](2,2), WithinRel(H(2,1,2)*Ji(1,1) + H(2,2,2)*Ji(2,1)));

  REQUIRE_THAT(dJdX[1](1,1), WithinRel(H(1,1,1)*Ji(1,2) + H(1,1,2)*Ji(2,2)));
  REQUIRE_THAT(dJdX[1](1,2), WithinRel(H(1,1,2)*Ji(1,2) + H(1,2,2)*Ji(2,2)));
  REQUIRE_THAT(dJdX[1](2,1), WithinRel(H(2,1,1)*Ji(1,2) + H(2,1,2)*Ji(2,2)));
  REQUIRE_THAT(dJdX[1](2,2), WithinRel(H(2,1,2)*Ji(1,2) + H(2,2,2)*Ji(2,2)));
}


TEST_CASE("TestPiolaMapping.GradDetJ2D")
{
  ASMs2D p;
  std::stringstream g2(spline2D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  double u = 0.1;
  double v = 0.1;

  Vector N;
  Matrix X, dNdu;
  Matrix J, Ji, dNdX;
  Matrix3D d2Ndu2, H;
  p.extractBasis(u, v, N, dNdu, d2Ndu2);
  p.getElementCoordinates(X, 1);
  utl::Jacobian(Ji, dNdX, X, dNdu, true);
  H.multiply(X,d2Ndu2);
  J.multiply(X,dNdu); // J = X * dNdu

  std::vector<Real> det = utl::determinantGradient(J, Ji, H);

  double Ju = -1.0;
  double Jv =  3.0 * (v - u) + 14.0;

  REQUIRE_THAT(det[0], WithinRel(Ju * Ji(1,1) + Jv * Ji(2,1)));
  REQUIRE_THAT(det[1], WithinRel(Ju * Ji(1,2) + Jv * Ji(2,2)));
}


TEST_CASE("TestPiolaMapping.Basis3D")
{
  ASMs3D p;
  std::stringstream g2(spline3D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs3Dmx b({1,1,1});
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline3D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  constexpr double u = 0.1;
  constexpr double v = 0.1;
  constexpr double w = 0.1;

  Vector N;
  Matrix X, dNdu;
  Matrix J, Ji, dNdX;
  p.extractBasis(u, v, w, N, dNdu);
  p.getElementCoordinates(X, 1);
  double detJ = utl::Jacobian(Ji, dNdX, X, dNdu, true);
  J.multiply(X,dNdu); // J = X * dNdu

  Go::BasisPts spline1, spline2, spline3;
  b.getBasis(1)->computeBasis(u,v,w,spline1);
  b.getBasis(2)->computeBasis(u,v,w,spline2);
  b.getBasis(3)->computeBasis(u,v,w,spline3);
  MxFiniteElement fe({spline1.basisValues.size(),
                      spline2.basisValues.size(),
                      spline3.basisValues.size()});
  fe.basis(1) = spline1.basisValues;
  fe.basis(2) = spline2.basisValues;
  fe.basis(3) = spline3.basisValues;
  const auto q = std::array<std::function<double(double)>,3> {
      [](double x) { return (1.0 - x) * (1.0 - x); },
      [](double x) { return 2.0 * x * (1.0 - x); },
      [](double x) { return x * x; },
  };

  const auto c = std::array<std::function<double(double)>,4> {
    [](double x) { return (1.0 - x) * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * x * (1.0 - x); },
    [](double x) { return x * x * x; },
  };

  fe.piolaBasis(detJ, J);

  size_t n = 1;
  for (size_t k = 0; k < 3; ++k)
    for (size_t j = 0; j < 3; ++j)
      for (size_t i = 0; i < 4; ++i, ++n) {
        REQUIRE_THAT(fe.P_contra.N(1,n), WithinRel(2.0 * u * c[i](u) * q[j](v) * q[k](w) / detJ));
        REQUIRE_THAT(fe.P_contra.N(2,n), WithinAbs(0.0 * c[i](u) * q[j](v) * q[k](w) / detJ, 1e-13));
        REQUIRE_THAT(fe.P_contra.N(3,n), WithinRel(2.0 * u * c[i](u) * q[j](v) * q[k](w) / detJ));
      }

  for (size_t k = 0; k < 3; ++k)
    for (size_t j = 0; j < 4; ++j)
      for (size_t i = 0; i < 3; ++i, ++n) {
        REQUIRE_THAT(fe.P_contra.N(1,n), WithinRel(2.0 * v * w * q[i](u) * c[j](v) * q[k](w) / detJ));
        REQUIRE_THAT(fe.P_contra.N(2,n), WithinRel(        2.0 * q[i](u) * c[j](v) * q[k](w) / detJ));
        REQUIRE_THAT(fe.P_contra.N(3,n), WithinAbs(        0.0 * q[i](u) * c[j](v) * q[k](w) / detJ, 1e-13));
      }

  for (size_t k = 0; k < 4; ++k)
    for (size_t j = 0; j < 3; ++j)
      for (size_t i = 0; i < 3; ++i, ++n) {
        REQUIRE_THAT(fe.P_contra.N(1,n), WithinRel(      v * v * q[i](u) * q[j](v) * c[k](w) / detJ));
        REQUIRE_THAT(fe.P_contra.N(2,n), WithinRel(3.0 * w * w * q[i](u) * q[j](v) * c[k](w) / detJ));
        REQUIRE_THAT(fe.P_contra.N(3,n), WithinRel(        3.0 * q[i](u) * q[j](v) * c[k](w) / detJ));
      }
}


TEST_CASE("TestPiolaMapping.Gradient3D")
{
  ASMs3D p;
  std::stringstream g2(spline3D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs3Dmx b({1,1,1});
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline3D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  constexpr double u = 0.1;
  constexpr double v = 0.1;
  constexpr double w = 0.1;

  BasisValues bfs(4);

  Go::BasisDerivs spline1, spline2, spline3;
  b.getBasis(1)->computeBasis(u,v,w,spline1);
  b.getBasis(2)->computeBasis(u,v,w,spline2);
  b.getBasis(3)->computeBasis(u,v,w,spline3);
  MxFiniteElement fe({spline1.basisValues.size(),
                      spline2.basisValues.size(),
                      spline3.basisValues.size()});
  SplineUtils::extractBasis(spline1, fe.basis(1), bfs[0].dNdu);
  SplineUtils::extractBasis(spline2, fe.basis(2), bfs[1].dNdu);
  SplineUtils::extractBasis(spline3, fe.basis(3), bfs[2].dNdu);

  Matrix X, J, Ji, dNdX;
  Matrix3D H;
  p.extractBasis(u, v, w, bfs.back().N, bfs.back().dNdu, bfs.back().d2Ndu2);
  p.getElementCoordinates(X, 1);
  double detJ = fe.detJxW = utl::Jacobian(Ji, dNdX, X, bfs.back().dNdu, true);
  H.multiply(X,bfs.back().d2Ndu2);
  J.multiply(X,bfs.back().dNdu); // J = X * dNdu

  const auto q = std::array<std::function<double(double)>,3> {
      [](double x) { return (1.0 - x) * (1.0 - x); },
      [](double x) { return 2.0 * x * (1.0 - x); },
      [](double x) { return x * x; },
  };

  const auto qd = std::array<std::function<double(double)>,3> {
      [](double x) { return -2.0 * (1.0 - x); },
      [](double x) { return 2.0 - 4.0 * x; },
      [](double x) { return 2.0 * x; },
  };

  const auto c = std::array<std::function<double(double)>,4> {
    [](double x) { return (1.0 - x) * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * (1.0 - x) * (1.0 - x); },
    [](double x) { return 3.0 * x * x * (1.0 - x); },
    [](double x) { return x * x * x; },
  };

  const auto cd = std::array<std::function<double(double)>,4> {
    [](double x) { return -3.0 * (1.0 - x) * (1.0 - x); },
    [](double x) { return 9.0 * x * x - 12.0 * x + 3.0; },
    [](double x) { return 3.0 * (2.0 - 3.0 * x) * x; },
    [](double x) { return 3.0 * x * x; },
  };

  fe.piolaMapping(Ji, X, bfs);
  std::vector<Real> det = utl::determinantGradient(J, Ji, H);
  Matrices dJdX = utl::jacobianGradient(Ji, H);

  size_t n = 1;
  for (size_t k = 0; k < 3; ++k)
    for (size_t j = 0; j < 3; ++j)
      for (size_t i = 0; i < 4; ++i, ++n)
        for (size_t d1 = 1; d1 <= 3; ++d1)
          for (size_t d2 = 1; d2 <= 3; ++d2)
            REQUIRE_THAT(fe.P_contra.dNdX(d1 + 3 * (d2-1),n),
                         WithinAbs((-det[d2-1] / (detJ * detJ) * J(d1,1) +
                         dJdX[d2-1](d1,1) / detJ) * c[i](u) * q[j](v) * q[k](w) +
                         J(d1,1) * (cd[i](u) * q[j](v) * q[k](w) * Ji(1,d2) +
                                    c[i](u) * qd[j](v) * q[k](w) * Ji(2,d2) +
                                    c[i](u) * q[j](v) * qd[k](w) * Ji(3,d2)) / detJ, 1e-13));

  for (size_t k = 0; k < 3; ++k)
    for (size_t j = 0; j < 4; ++j)
      for (size_t i = 0; i < 3; ++i, ++n)
        for (size_t d1 = 1; d1 <= 3; ++d1)
          for (size_t d2 = 1; d2 <= 3; ++d2)
            REQUIRE_THAT(fe.P_contra.dNdX(d1 + 3 * (d2-1),n),
                         WithinAbs((-det[d2-1] / (detJ * detJ) * J(d1,2) +
                         dJdX[d2-1](d1,2) / detJ) * q[i](u) * c[j](v) * q[k](w) +
                         J(d1,2) * (qd[i](u) * c[j](v) * q[k](w) * Ji(1,d2) +
                                    q[i](u) * cd[j](v) * q[k](w) * Ji(2,d2) +
                                    q[i](u) * c[j](v) * qd[k](w) * Ji(3,d2)) / detJ, 1e-13));

  for (size_t k = 0; k < 4; ++k)
    for (size_t j = 0; j < 3; ++j)
      for (size_t i = 0; i < 3; ++i, ++n)
        for (size_t d1 = 1; d1 <= 3; ++d1)
          for (size_t d2 = 1; d2 <= 3; ++d2)
            REQUIRE_THAT(fe.P_contra.dNdX(d1 + 3 * (d2-1),n),
                         WithinAbs((-det[d2-1] / (detJ * detJ) * J(d1,3) +
                         dJdX[d2-1](d1,3) / detJ) * q[i](u) * q[j](v) * c[k](w) +
                         J(d1,3) * (qd[i](u) * q[j](v) * c[k](w) * Ji(1,d2) +
                                    q[i](u) * qd[j](v) * c[k](w) * Ji(2,d2) +
                                    q[i](u) * q[j](v) * cd[k](w) * Ji(3,d2)) / detJ, 1e-13));
}


TEST_CASE("TestPiolaMapping.GradJ3D")
{
  ASMs3D p;
  std::stringstream g2(spline3D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  Vec3 Xp;
  double u = 0.1;
  double v = 0.1;
  double w = 0.1;
  SplineUtils::point(Xp, u, v, w, p.getBasis());
  REQUIRE_THAT(Xp[0], WithinRel(u * u + v * v * w));
  REQUIRE_THAT(Xp[1], WithinRel(2.0 * v + w * w * w));
  REQUIRE_THAT(Xp[2], WithinRel(3.0 * w + u * u));

  Vector N;
  Matrix X, dNdu;
  Matrix J, Ji, dNdX;
  Matrix3D d2Ndu2, H;
  p.extractBasis(u, v, w, N, dNdu, d2Ndu2);
  p.getElementCoordinates(X, 1);
  double detJ = utl::Jacobian(Ji, dNdX, X, dNdu, true);
  H.multiply(X,d2Ndu2);
  J.multiply(X,dNdu); // J = X * dNdu

  REQUIRE_THAT(J(1,1), WithinRel(2.0 * u));
  REQUIRE_THAT(J(1,2), WithinRel(2.0 * v * w));
  REQUIRE_THAT(J(1,3), WithinRel(v * v));
  REQUIRE_THAT(J(2,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(J(2,2), WithinRel(2.0));
  REQUIRE_THAT(J(2,3), WithinRel(3.0 * w * w));
  REQUIRE_THAT(J(3,1), WithinRel(2.0 * u));
  REQUIRE_THAT(J(3,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(J(3,3), WithinRel(3.0));

  auto det = [](const double a,
                const double b,
                const double c,
                const double d)
  {
      return a*d - b*c;
  };

  double detRef =   J(1,1) * det(J(2,2), J(2,3), J(3,2), J(3,3))
                  - J(1,2) * det(J(2,1), J(2,3), J(3,1), J(3,3))
                  + J(1,3) * det(J(2,1), J(2,2), J(3,1), J(3,2));

  REQUIRE_THAT(detRef, WithinRel(detJ));

  REQUIRE_THAT(Ji(1,1), WithinRel( det(J(2,2), J(1,3), J(3,2), J(3,3)) / detJ));
  REQUIRE_THAT(Ji(1,2), WithinRel(-det(J(1,2), J(1,3), J(3,2), J(3,3)) / detJ));
  REQUIRE_THAT(Ji(1,3), WithinRel( det(J(1,2), J(2,2), J(1,3), J(2,3)) / detJ));
  REQUIRE_THAT(Ji(2,1), WithinRel(-det(J(2,1), J(2,3), J(3,1), J(3,3)) / detJ));
  REQUIRE_THAT(Ji(2,2), WithinRel( det(J(1,1), J(1,3), J(3,1), J(3,3)) / detJ));
  REQUIRE_THAT(Ji(2,3), WithinRel(-det(J(1,1), J(1,3), J(2,1), J(2,3)) / detJ));
  REQUIRE_THAT(Ji(3,1), WithinRel( det(J(2,1), J(2,2), J(3,1), J(3,2)) / detJ));
  REQUIRE_THAT(Ji(3,2), WithinRel(-det(J(1,1), J(1,2), J(3,1), J(3,2)) / detJ));
  REQUIRE_THAT(Ji(3,3), WithinRel( det(J(1,1), J(1,2), J(2,1), J(2,2)) / detJ));

  REQUIRE_THAT(H(1,1,1), WithinRel(2.0));
  REQUIRE_THAT(H(1,1,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(1,1,3), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(1,2,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(1,2,2), WithinRel(2.0*w));
  REQUIRE_THAT(H(1,2,3), WithinRel(2.0*v));
  REQUIRE_THAT(H(1,3,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(1,3,2), WithinRel(2.0*v));
  REQUIRE_THAT(H(1,3,3), WithinAbs(0.0, 1e-13));

  REQUIRE_THAT(H(2,1,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,1,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,1,3), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,2,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,2,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,2,3), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,3,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,3,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(2,3,3), WithinRel(6.0*w));

  REQUIRE_THAT(H(3,1,1), WithinRel(2.0));
  REQUIRE_THAT(H(3,1,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,1,3), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,2,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,2,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,2,3), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,3,1), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,3,2), WithinAbs(0.0, 1e-13));
  REQUIRE_THAT(H(3,3,3), WithinAbs(0.0, 1e-13));

  Matrices dJdX = utl::jacobianGradient(Ji, H);

  REQUIRE_THAT(dJdX[0](1,1), WithinRel(H(1,1,1)*Ji(1,1) + H(1,1,2)*Ji(2,1) + H(1,1,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](1,2), WithinRel(H(1,1,2)*Ji(1,1) + H(1,2,2)*Ji(2,1) + H(1,2,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](1,3), WithinRel(H(1,1,3)*Ji(1,1) + H(1,2,3)*Ji(2,1) + H(1,3,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](2,1), WithinRel(H(2,1,1)*Ji(1,1) + H(2,1,2)*Ji(2,1) + H(2,1,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](2,2), WithinRel(H(2,1,2)*Ji(1,1) + H(2,2,2)*Ji(2,1) + H(2,2,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](2,3), WithinRel(H(2,1,3)*Ji(1,1) + H(2,2,3)*Ji(2,1) + H(2,3,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](3,1), WithinRel(H(3,1,1)*Ji(1,1) + H(3,1,2)*Ji(2,1) + H(3,1,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](3,2), WithinRel(H(3,1,2)*Ji(1,1) + H(3,2,2)*Ji(2,1) + H(3,2,3)*Ji(3,1)));
  REQUIRE_THAT(dJdX[0](3,3), WithinRel(H(3,1,3)*Ji(1,1) + H(3,2,3)*Ji(2,1) + H(3,3,3)*Ji(3,1)));

  REQUIRE_THAT(dJdX[1](1,1), WithinRel(H(1,1,1)*Ji(1,2) + H(1,1,2)*Ji(2,2) + H(1,1,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](1,2), WithinRel(H(1,1,2)*Ji(1,2) + H(1,2,2)*Ji(2,2) + H(1,2,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](1,3), WithinRel(H(1,1,3)*Ji(1,2) + H(1,2,3)*Ji(2,2) + H(1,3,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](2,1), WithinRel(H(2,1,1)*Ji(1,2) + H(2,1,2)*Ji(2,2) + H(2,1,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](2,2), WithinRel(H(2,1,2)*Ji(1,2) + H(2,2,2)*Ji(2,2) + H(2,2,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](2,3), WithinRel(H(2,1,3)*Ji(1,2) + H(2,2,3)*Ji(2,2) + H(2,3,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](3,1), WithinRel(H(3,1,1)*Ji(1,2) + H(3,1,2)*Ji(2,2) + H(3,1,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](3,2), WithinRel(H(3,1,2)*Ji(1,2) + H(3,2,2)*Ji(2,2) + H(3,2,3)*Ji(3,2)));
  REQUIRE_THAT(dJdX[1](3,3), WithinRel(H(3,1,3)*Ji(1,2) + H(3,2,3)*Ji(2,2) + H(3,3,3)*Ji(3,2)));

  REQUIRE_THAT(dJdX[2](1,1), WithinRel(H(1,1,1)*Ji(1,3) + H(1,1,2)*Ji(2,3) + H(1,1,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](1,2), WithinRel(H(1,1,2)*Ji(1,3) + H(1,2,2)*Ji(2,3) + H(1,2,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](1,3), WithinRel(H(1,1,3)*Ji(1,3) + H(1,2,3)*Ji(2,3) + H(1,3,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](2,1), WithinRel(H(2,1,1)*Ji(1,3) + H(2,1,2)*Ji(2,3) + H(2,1,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](2,2), WithinRel(H(2,1,2)*Ji(1,3) + H(2,2,2)*Ji(2,3) + H(2,2,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](2,3), WithinRel(H(2,1,3)*Ji(1,3) + H(2,2,3)*Ji(2,3) + H(2,3,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](3,1), WithinRel(H(3,1,1)*Ji(1,3) + H(3,1,2)*Ji(2,3) + H(3,1,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](3,2), WithinRel(H(3,1,2)*Ji(1,3) + H(3,2,2)*Ji(2,3) + H(3,2,3)*Ji(3,3)));
  REQUIRE_THAT(dJdX[2](3,3), WithinRel(H(3,1,3)*Ji(1,3) + H(3,2,3)*Ji(2,3) + H(3,3,3)*Ji(3,3)));
}


TEST_CASE("TestPiolaMapping.GradDetJ3D")
{
  ASMs3D p;
  std::stringstream g2(spline3D);

  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  double u = 0.1;
  double v = 0.1;
  double w = 0.1;

  Vector N;
  Matrix X, dNdu;
  Matrix J, Ji, dNdX;
  Matrix3D d2Ndu2, H;
  p.extractBasis(u, v, w, N, dNdu, d2Ndu2);
  p.getElementCoordinates(X, 1);
  utl::Jacobian(Ji, dNdX, X, dNdu, true);
  H.multiply(X,d2Ndu2);
  J.multiply(X,dNdu); // J = X * dNdu

  utl::vector<Real> ddet = utl::determinantGradient(J, Ji, H);
  utl::vector<Real> ddetu(3);

  ddetu(1) =  H(1,1,1) * (J(2,2) * J(3,3) - J(2,3) * J(3,2))
            + J(1,1) * (  H(2,2,1) * J(3,3) + J(2,2) * H(3,3,1)
                        - H(2,3,1)*J(3,2) - J(2,3) * H(3,2,1))
            - H(1,2,1) * (J(2,1)*J(3,3) - J(2,3) * J(3,1))
            - J(1,2) * (  H(2,1,1)*J(3,3) + J(2,1)*H(3,3,1)
                        - H(2,3,1)*J(3,1) - J(2,3)*H(3,1,1))
            + H(1,3,1) * (J(2,1)*J(3,2) - J(2,2)*J(3,1))
            + J(1,3) * (  H(2,1,1)*J(3,2) + J(2,1)*H(3,2,1)
                        - H(2,2,1)*J(3,1) - J(2,2)* H(3,1,1));
  ddetu(2) =  H(1,1,2) * (J(2,2) * J(3,3) - J(2,3) * J(3,2))
            + J(1,1) * (  H(2,2,2)*J(3,3) + J(2,2)*H(3,3,2)
                        - H(2,3,2)*J(3,2) - J(2,3)*H(3,2,2))
            - H(1,2,2) *  (J(2,1)*J(3,3) - J(2,3) * J(3,1))
            - J(1,2) * (  H(2,1,2)*J(3,3) + J(2,1) * H(3,3,2)
                        - H(2,3,2)*J(3,1) - J(2,3)*H(3,1,2))
            + H(1,3,2) * (J(2,1)*J(3,2) - J(2,2)*J(3,1))
            + J(1,3) * (  H(2,1,2) * J(3,2) + J(2,1) * H(3,2,2)
                        - H(2,2,2) * J(3,1) - J(2,2) * H(3,1,2));
  ddetu(3) =  H(1,1,3) * (J(2,2) * J(3,3) - J(2,3) * J(3,2))
            + J(1,1) * (  H(2,2,3)*J(3,3) + J(2,2)*H(3,3,3)
                        - H(2,3,3)*J(3,2) - J(2,3)*H(3,2,3))
            - H(1,2,3) * (J(2,1)*J(3,3) - J(2,3) * J(3,1))
            - J(1,2) * (  H(2,1,3)*J(3,3) + J(2,1) * H(3,3,3)
                        - H(2,3,3)*J(3,1) - J(2,3)*H(3,1,3))
            + H(1,3,3) * (J(2,1)*J(3,2) - J(2,2)*J(3,1))
            + J(1,3) * (  H(2,1,3)*J(3,2) + J(2,1)*H(3,2,3)
                        - H(2,2,3)*J(3,1) - J(2,2)*H(3,1,3));

  REQUIRE_THAT(ddet(1), WithinRel(ddetu(1) * Ji(1,1) + ddetu(2) * Ji(2,1) + ddetu(3) * Ji(3,1)));
  REQUIRE_THAT(ddet(2), WithinRel(ddetu(1) * Ji(1,2) + ddetu(2) * Ji(2,2) + ddetu(3) * Ji(3,2)));
  REQUIRE_THAT(ddet(3), WithinRel(ddetu(1) * Ji(1,3) + ddetu(2) * Ji(2,3) + ddetu(3) * Ji(3,3)));
}


namespace {

//! \brief Evaluates the covariant Piola mapping at a point of a 2D patch.
MxFiniteElement covariant2D (ASMs2D& p, ASMs2Dmx& b,
                             double u, double v, Matrix& J, Matrix& Nhat)
{
  BasisValues bfs(3);
  Go::BasisDerivsSf spline1, spline2;
  b.getBasis(1)->computeBasis(u,v,spline1);
  b.getBasis(2)->computeBasis(u,v,spline2);
  MxFiniteElement fe({spline1.basisValues.size(), spline2.basisValues.size()});
  SplineUtils::extractBasis(spline1, fe.basis(1), bfs[0].dNdu);
  SplineUtils::extractBasis(spline2, fe.basis(2), bfs[1].dNdu);

  Matrix X, Ji, dNdX;
  p.extractBasis(u, v, bfs.back().N, bfs.back().dNdu, bfs.back().d2Ndu2);
  p.getElementCoordinates(X, 1);
  fe.detJxW = utl::Jacobian(Ji, dNdX, X, bfs.back().dNdu, true);
  J.multiply(X,bfs.back().dNdu);
  fe.piolaMapping(Ji, X, bfs, false, true);

  Nhat.resize(2, fe.basis(1).size() + fe.basis(2).size());
  for (size_t i = 1; i <= fe.basis(1).size(); ++i)
    Nhat(1,i) = fe.basis(1)(i);
  for (size_t i = 1; i <= fe.basis(2).size(); ++i)
    Nhat(2,fe.basis(1).size()+i) = fe.basis(2)(i);

  return fe;
}


//! \brief Evaluates the covariant Piola mapping at a point of a 3D patch.
MxFiniteElement covariant3D (ASMs3D& p, ASMs3Dmx& b,
                             double u, double v, double w,
                             Matrix& J, Matrix& Nhat)
{
  BasisValues bfs(4);
  std::array<Go::BasisDerivs,3> spline;
  for (int d = 0; d < 3; ++d)
    b.getBasis(d+1)->computeBasis(u,v,w,spline[d]);
  MxFiniteElement fe({spline[0].basisValues.size(),
                      spline[1].basisValues.size(),
                      spline[2].basisValues.size()});
  for (int d = 0; d < 3; ++d)
    SplineUtils::extractBasis(spline[d], fe.basis(d+1), bfs[d].dNdu);

  Matrix X, Ji, dNdX;
  p.extractBasis(u, v, w, bfs.back().N, bfs.back().dNdu, bfs.back().d2Ndu2);
  p.getElementCoordinates(X, 1);
  fe.detJxW = utl::Jacobian(Ji, dNdX, X, bfs.back().dNdu, true);
  J.multiply(X,bfs.back().dNdu);
  fe.piolaMapping(Ji, X, bfs, false, true);

  size_t np = 0;
  for (int d = 1; d <= 3; ++d)
    np += fe.basis(d).size();
  Nhat.resize(3, np);
  size_t k = 1;
  for (int d = 1; d <= 3; ++d)
    for (size_t i = 1; i <= fe.basis(d).size(); ++i, ++k)
      Nhat(d,k) = fe.basis(d)(i);

  return fe;
}


/*!
  \brief Checks a covariant Piola mapping against its definition.
  \details The values must satisfy J^T N = Nhat, and the derivatives
  must match central differences of the values in each parametric direction.
*/

void checkCovariant (const std::function<MxFiniteElement(const RealArray&,
                                                         Matrix&, Matrix&)>& eval,
                     const RealArray& par)
{
  const size_t dim = par.size();
  Matrix J, Nhat;
  const MxFiniteElement fe = eval(par, J, Nhat);
  REQUIRE(fe.P_co.N.rows() == dim);
  REQUIRE(fe.P_co.dNdX.rows() == dim*dim);
  REQUIRE(fe.P_co.dNdX.cols() == fe.P_co.N.cols());

  Matrix JtN;
  JtN.multiply(J, fe.P_co.N, true);
  for (size_t k = 1; k <= Nhat.cols(); ++k)
    for (size_t j = 1; j <= dim; ++j)
      REQUIRE_THAT(JtN(j,k), WithinAbs(Nhat(j,k), 1e-12));

  constexpr double h = 1e-6;
  for (size_t p = 1; p <= dim; ++p) {
    RealArray parP(par), parM(par);
    parP[p-1] += h;
    parM[p-1] -= h;
    Matrix Jtmp, Ntmp;
    const MxFiniteElement feP = eval(parP, Jtmp, Ntmp);
    const MxFiniteElement feM = eval(parM, Jtmp, Ntmp);
    for (size_t k = 1; k <= Nhat.cols(); ++k)
      for (size_t j = 1; j <= dim; ++j) {
        // dN_j/du_p = sum_d dN_j/dX_d * dX_d/du_p
        double dNdu = 0.0;
        for (size_t d = 1; d <= dim; ++d)
          dNdu += fe.P_co.dNdX((d-1)*dim+j,k) * J(d,p);
        const double fd = (feP.P_co.N(j,k) - feM.P_co.N(j,k)) / (2.0*h);
        REQUIRE_THAT(dNdu, WithinAbs(fd, 1e-6));
      }
  }
}

}


TEST_CASE("TestPiolaMapping.Covariant2D")
{
  ASMs2D p;
  std::stringstream g2(spline2D);
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs2Dmx b(2, {1,1,1});
  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  std::stringstream basis(spline2D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  const auto eval = [&p,&b](const RealArray& par, Matrix& J, Matrix& Nhat)
  {
    return covariant2D(p, b, par[0], par[1], J, Nhat);
  };

  const RealArray par = GENERATE(RealArray{0.1, 0.1},
                                 RealArray{0.3, 0.8},
                                 RealArray{0.7, 0.4});
  checkCovariant(eval, par);
}


TEST_CASE("TestPiolaMapping.CurlRouting2D")
{
  // A curl-compatible patch evaluates its field with the covariant mapping,
  // with the same geometry as the patch of the reference mapping
  ASMs2D p;
  std::stringstream g2(spline2D);
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  ASMs2Dmx b(2, {1,1,1});
  std::stringstream g2b(spline2D);
  REQUIRE(b.read(g2b));
  REQUIRE(b.generateFEMTopology());

  const size_t n = b.getNoNodes(1) + b.getNoNodes(2);
  Vector c(n);
  for (size_t i = 1; i <= n; ++i)
    c(i) = 1.0 + 0.37*i;

  const RealArray par = GENERATE(RealArray{0.1, 0.1},
                                 RealArray{0.3, 0.8},
                                 RealArray{0.7, 0.4});
  const std::array<RealArray,2> gpar{RealArray{par[0]}, RealArray{par[1]}};
  Matrix sField;
  REQUIRE(b.evalSolutionPiola(sField, c, gpar.data(), false, false));

  // The patch has a single element, so its local and global DOFs coincide
  Matrix J, Nhat;
  const MxFiniteElement fe = covariant2D(p, b, par[0], par[1], J, Nhat);
  Vector ref;
  fe.P_co.N.multiply(c, ref);
  REQUIRE(sField.rows() == 2);
  REQUIRE(sField.cols() == 1);
  for (size_t d = 1; d <= 2; ++d)
    REQUIRE_THAT(sField(d,1), WithinAbs(ref(d), 1e-12));
}


TEST_CASE("TestPiolaMapping.CurlRouting3D")
{
  // A curl-compatible patch evaluates its field with the covariant mapping,
  // with the same geometry as the patch of the reference mapping
  ASMs3D p;
  std::stringstream g3(spline3D);
  REQUIRE(p.read(g3));
  REQUIRE(p.generateFEMTopology());

  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  ASMs3Dmx b({1,1,1,1});
  std::stringstream g3b(spline3D);
  REQUIRE(b.read(g3b));
  REQUIRE(b.generateFEMTopology());

  const size_t n = b.getNoNodes(1) + b.getNoNodes(2) + b.getNoNodes(3);
  Vector c(n);
  for (size_t i = 1; i <= n; ++i)
    c(i) = 1.0 + 0.37*i;

  const RealArray par = GENERATE(RealArray{0.1, 0.1, 0.1},
                                 RealArray{0.3, 0.8, 0.5},
                                 RealArray{0.7, 0.4, 0.9});
  const std::array<RealArray,3> gpar{RealArray{par[0]}, RealArray{par[1]},
                                     RealArray{par[2]}};
  Matrix sField;
  REQUIRE(b.evalSolutionPiola(sField, c, gpar.data(), false, false));

  // The patch has a single element, so its local and global DOFs coincide
  Matrix J, Nhat;
  const MxFiniteElement fe = covariant3D(p, b, par[0], par[1], par[2], J, Nhat);
  Vector ref;
  fe.P_co.N.multiply(c, ref);
  REQUIRE(sField.rows() == 3);
  REQUIRE(sField.cols() == 1);
  for (size_t d = 1; d <= 3; ++d)
    REQUIRE_THAT(sField(d,1), WithinAbs(ref(d), 1e-12));
}


TEST_CASE("TestPiolaMapping.Covariant3D")
{
  ASMs3D p;
  std::stringstream g3(spline3D);
  REQUIRE(p.read(g3));
  REQUIRE(p.generateFEMTopology());

  ASMs3Dmx b({1,1,1});
  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  std::stringstream basis(spline3D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  const auto eval = [&p,&b](const RealArray& par, Matrix& J, Matrix& Nhat)
  {
    return covariant3D(p, b, par[0], par[1], par[2], J, Nhat);
  };

  const RealArray par = GENERATE(RealArray{0.1, 0.1, 0.1},
                                 RealArray{0.3, 0.8, 0.5},
                                 RealArray{0.7, 0.4, 0.9});
  checkCovariant(eval, par);
}


//! \brief A bicubic geometry with all its third derivatives non-zero.
static const char* spline2D_cubic = R"(200 1 0 0
2 0
4 4
0 0 0 0 1 1 1 1
4 4
0 0 0 0 1 1 1 1
0 0
0.35 -0.05
0.7 0.1
1.1 0
-0.05 0.3
0.42 0.37
0.61 0.28
1.05 0.4
0.1 0.7
0.3 0.62
0.75 0.78
0.95 0.66
0 1
0.38 1.1
0.64 0.95
1.05 1.08
)";


namespace {

//! \brief Evaluates a Piola mapping with second derivatives on a 2D patch.
MxFiniteElement hessian2D (const ASMs2D& p, const ASMs2Dmx& b,
                           const RealArray& par, bool covariant, Matrix& J)
{
  const double u = par[0], v = par[1];
  BasisValues bfs(3);
  Go::BasisDerivsSf2 spline1, spline2;
  b.getBasis(1)->computeBasis(u,v,spline1);
  b.getBasis(2)->computeBasis(u,v,spline2);
  MxFiniteElement fe({spline1.basisValues.size(), spline2.basisValues.size()});
  SplineUtils::extractBasis(spline1, fe.basis(1), bfs[0].dNdu, bfs[0].d2Ndu2);
  SplineUtils::extractBasis(spline2, fe.basis(2), bfs[1].dNdu, bfs[1].d2Ndu2);

  Go::BasisDerivsSf3 geo;
  p.getBasis()->computeBasis(u,v,geo);
  SplineUtils::extractBasis(geo, bfs.back().N, bfs.back().dNdu,
                            bfs.back().d2Ndu2, bfs.back().d3Ndu3);

  Matrix X, Ji, dNdX;
  p.getElementCoordinates(X, 1);
  fe.detJxW = utl::Jacobian(Ji, dNdX, X, bfs.back().dNdu, true);
  J.multiply(X,bfs.back().dNdu);
  fe.piolaMapping(Ji, X, bfs, !covariant, covariant);
  REQUIRE(fe.piolaHessian(Ji, X, bfs, !covariant, covariant));
  return fe;
}


//! \brief Evaluates a Piola mapping with second derivatives on a 3D patch.
MxFiniteElement hessian3D (const ASMs3D& p, const ASMs3Dmx& b,
                           const RealArray& par, bool covariant, Matrix& J)
{
  BasisValues bfs(4);
  std::array<Go::BasisDerivs2,3> spline;
  for (int d = 0; d < 3; ++d)
    b.getBasis(d+1)->computeBasis(par[0],par[1],par[2],spline[d]);
  MxFiniteElement fe({spline[0].basisValues.size(),
                      spline[1].basisValues.size(),
                      spline[2].basisValues.size()});
  for (int d = 0; d < 3; ++d)
    SplineUtils::extractBasis(spline[d], fe.basis(d+1),
                              bfs[d].dNdu, bfs[d].d2Ndu2);

  p.extractBasis(par[0], par[1], par[2], bfs.back().N, bfs.back().dNdu,
                 bfs.back().d2Ndu2, bfs.back().d3Ndu3);

  Matrix X, Ji, dNdX;
  p.getElementCoordinates(X, 1);
  fe.detJxW = utl::Jacobian(Ji, dNdX, X, bfs.back().dNdu, true);
  J.multiply(X,bfs.back().dNdu);
  fe.piolaMapping(Ji, X, bfs, !covariant, covariant);
  REQUIRE(fe.piolaHessian(Ji, X, bfs, !covariant, covariant));
  return fe;
}


/*!
  \brief Checks the second derivatives of a Piola mapping.
  \details They must be symmetric, and match central differences of the
  first derivatives in each parametric direction, i.e.,
  d(dN_j/dX_b)/du_p = sum_a d2N_j/dX_a dX_b * dX_a/du_p.
*/

void checkHessian (const std::function<MxFiniteElement(const RealArray&,
                                                       Matrix&)>& eval,
                   const RealArray& par, bool covariant)
{
  const size_t dim = par.size();
  Matrix J;
  const MxFiniteElement fe = eval(par, J);
  const MxFiniteElement::PiolaBasis& P = covariant ? fe.P_co : fe.P_contra;
  REQUIRE(P.d2NdX2.rows() == dim*dim*dim);
  REQUIRE(P.d2NdX2.cols() == P.N.cols());

  auto row = [dim](size_t a, size_t b, size_t j)
  { return ((a-1)*dim + b-1)*dim + j; };

  double hmax = 0.0;
  for (size_t k = 1; k <= P.N.cols(); ++k)
    for (size_t a = 1; a <= dim; ++a)
      for (size_t b = 1; b <= dim; ++b)
        for (size_t j = 1; j <= dim; ++j) {
          REQUIRE_THAT(P.d2NdX2(row(a,b,j),k),
                       WithinAbs(P.d2NdX2(row(b,a,j),k), 1e-10));
          hmax = std::max(hmax, std::fabs(P.d2NdX2(row(a,b,j),k)));
        }
  // The check is not to be vacuous
  REQUIRE(hmax > 0.1);

  constexpr double h = 1e-5;
  for (size_t p = 1; p <= dim; ++p) {
    RealArray parP(par), parM(par);
    parP[p-1] += h;
    parM[p-1] -= h;
    Matrix Jtmp;
    const MxFiniteElement feP = eval(parP, Jtmp);
    const MxFiniteElement feM = eval(parM, Jtmp);
    const Matrix& dP = covariant ? feP.P_co.dNdX : feP.P_contra.dNdX;
    const Matrix& dM = covariant ? feM.P_co.dNdX : feM.P_contra.dNdX;
    for (size_t k = 1; k <= P.N.cols(); ++k)
      for (size_t b = 1; b <= dim; ++b)
        for (size_t j = 1; j <= dim; ++j) {
          double d2 = 0.0;
          for (size_t a = 1; a <= dim; ++a)
            d2 += P.d2NdX2(row(a,b,j),k) * J(a,p);
          const size_t r = (b-1)*dim + j;
          const double fd = (dP(r,k) - dM(r,k)) / (2.0*h);
          REQUIRE_THAT(d2, WithinAbs(fd, 1e-5*std::max(1.0,std::fabs(fd))));
        }
  }
}

}


TEST_CASE("TestPiolaMapping.Hessian2D")
{
  ASMs2D p;
  std::stringstream g2(spline2D_cubic);
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  const bool covariant = GENERATE(false, true);
  ASMs2Dmx b(2, {1,1,1});
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline2D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  const auto eval = [&p,&b,covariant](const RealArray& par, Matrix& J)
  {
    return hessian2D(p, b, par, covariant, J);
  };

  const RealArray par = GENERATE(RealArray{0.1, 0.1},
                                 RealArray{0.3, 0.8},
                                 RealArray{0.7, 0.4});
  checkHessian(eval, par, covariant);
}


TEST_CASE("TestPiolaMapping.Hessian3D")
{
  ASMs3D p;
  std::stringstream g3(spline3D);
  REQUIRE(p.read(g3));
  REQUIRE(p.generateFEMTopology());

  const bool covariant = GENERATE(false, true);
  ASMs3Dmx b({1,1,1});
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline3D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  const auto eval = [&p,&b,covariant](const RealArray& par, Matrix& J)
  {
    return hessian3D(p, b, par, covariant, J);
  };

  const RealArray par = GENERATE(RealArray{0.1, 0.1, 0.1},
                                 RealArray{0.3, 0.8, 0.5},
                                 RealArray{0.7, 0.4, 0.9});
  checkHessian(eval, par, covariant);
}


TEST_CASE("TestPiolaMapping.HessianAffine2D")
{
  // On an affine geometry the mapping is constant, so the Hessian is the
  // mapped reference Hessian times the constant matrix of the mapping
  ASMs2D p;
  std::stringstream g2(spline2D_basis);
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  const bool covariant = GENERATE(false, true);
  ASMs2Dmx b(2, {1,1,1});
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline2D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  Matrix J;
  const RealArray par{0.3, 0.6};
  const MxFiniteElement fe = hessian2D(p, b, par, covariant, J);
  const MxFiniteElement::PiolaBasis& P = covariant ? fe.P_co : fe.P_contra;

  // The geometry is the identity, so J = I and A = I
  Go::BasisDerivsSf2 spline;
  size_t k = 1;
  for (int c = 1; c <= 2; ++c) {
    b.getBasis(c)->computeBasis(par[0],par[1],spline);
    Vector N;
    Matrix dNdu;
    Matrix3D d2Ndu2;
    SplineUtils::extractBasis(spline, N, dNdu, d2Ndu2);
    for (size_t n = 1; n <= N.size(); ++n, ++k)
      for (size_t a = 1; a <= 2; ++a)
        for (size_t bb = 1; bb <= 2; ++bb)
          for (size_t j = 1; j <= 2; ++j)
            REQUIRE_THAT(P.d2NdX2(((a-1)*2 + bb-1)*2 + j, k),
                         WithinAbs(j == size_t(c) ? d2Ndu2(n,a,bb) : 0.0, 1e-10));
  }
}


TEST_CASE("TestPiolaMapping.ThirdDerivativesAtKnot3D")
{
  // At an interior knot of a C2 cubic the third derivatives jump, so the
  // evaluation from each side must match one-sided differences on that side
  ASMs3D p;
  std::stringstream g3(spline3D);
  REQUIRE(p.read(g3));
  REQUIRE(p.uniformRefine(0,1));
  REQUIRE(p.generateFEMTopology());

  const bool fromRight = GENERATE(false, true);
  const double u = 0.5, v = 0.3, w = 0.6;
  Vector N, N2;
  Matrix dNdu, dNdu2;
  Matrix3D d2Ndu2, d2Ndu22;
  Matrix4D d3Ndu3;
  p.extractBasis(u, v, w, N, dNdu, d2Ndu2, d3Ndu3, fromRight);
  p.extractBasis(u, v, w, N2, dNdu2, d2Ndu22, fromRight);
  REQUIRE(N.size() == N2.size());
  REQUIRE(d3Ndu3.dim(1) == N.size());
  for (size_t n = 1; n <= N.size(); ++n) {
    REQUIRE_THAT(N(n), WithinAbs(N2(n), 1e-13));
    for (size_t a = 1; a <= 3; ++a) {
      REQUIRE_THAT(dNdu(n,a), WithinAbs(dNdu2(n,a), 1e-12));
      for (size_t b = 1; b <= 3; ++b)
        REQUIRE_THAT(d2Ndu2(n,a,b), WithinAbs(d2Ndu22(n,a,b), 1e-11));
    }
  }

  // Second order one-sided differences of the second derivatives in u,
  // evaluated inside the knot span on the chosen side
  constexpr double h = 1e-5;
  const double s = fromRight ? h : -h;
  std::array<Matrix3D,3> d2;
  for (int i = 0; i < 3; ++i)
    p.extractBasis(u + i*s, v, w, N2, dNdu2, d2[i], fromRight);
  double dmax = 0.0;
  for (size_t n = 1; n <= N.size(); ++n)
    for (size_t a = 1; a <= 3; ++a)
      for (size_t b = 1; b <= 3; ++b) {
        const double fd = (-3.0*d2[0](n,a,b) + 4.0*d2[1](n,a,b)
                           - d2[2](n,a,b)) / (2.0*s);
        REQUIRE_THAT(d3Ndu3(n,a,b,1), WithinAbs(fd, 1e-4*std::max(1.0,std::fabs(fd))));
        dmax = std::max(dmax, std::fabs(d3Ndu3(n,a,b,1)));
      }
  REQUIRE(dmax > 1.0);
}


TEST_CASE("TestPiolaMapping.Rational3D")
{
  // A rational volume has no third derivatives, its lower ones are those of
  // the polynomial volume when all weights are one, and the second
  // derivatives of a Piola mapping on it are refused
  Go::ObjectHeader head;
  Go::SplineVolume poly;
  std::stringstream g3(spline3D_basis);
  g3 >> head >> poly;
  RealArray coefs;
  coefs.reserve(4*poly.numCoefs(0)*poly.numCoefs(1)*poly.numCoefs(2));
  for (auto it = poly.coefs_begin(); it != poly.coefs_end(); it += 3) {
    coefs.insert(coefs.end(), it, it+3);
    coefs.push_back(1.0);
  }
  Go::SplineVolume rat(poly.basis(0), poly.basis(1), poly.basis(2),
                       coefs.begin(), 3, true);
  REQUIRE(rat.rational());

  std::stringstream g3r;
  rat.writeStandardHeader(g3r);
  rat.write(g3r);
  ASMs3D p, pp;
  REQUIRE(p.read(g3r));
  REQUIRE(p.generateFEMTopology());
  std::stringstream g3p(spline3D_basis);
  REQUIRE(pp.read(g3p));
  REQUIRE(pp.generateFEMTopology());

  const RealArray par{0.3, 0.8, 0.5};
  Vector N, N2;
  Matrix dNdu, dNdu2;
  Matrix3D d2Ndu2, d2Ndu22;
  Matrix4D d3Ndu3;
  p.extractBasis(par[0], par[1], par[2], N, dNdu, d2Ndu2, d3Ndu3);
  pp.extractBasis(par[0], par[1], par[2], N2, dNdu2, d2Ndu22);
  REQUIRE(d3Ndu3.empty());
  REQUIRE(N.size() == N2.size());
  for (size_t n = 1; n <= N.size(); ++n) {
    REQUIRE_THAT(N(n), WithinAbs(N2(n), 1e-13));
    for (size_t a = 1; a <= 3; ++a) {
      REQUIRE_THAT(dNdu(n,a), WithinAbs(dNdu2(n,a), 1e-12));
      for (size_t b = 1; b <= 3; ++b)
        REQUIRE_THAT(d2Ndu2(n,a,b), WithinAbs(d2Ndu22(n,a,b), 1e-11));
    }
  }

  const bool covariant = GENERATE(false, true);
  ASMs3Dmx b({1,1,1});
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  std::stringstream basis(spline3D_basis);
  REQUIRE(b.read(basis));
  REQUIRE(b.generateFEMTopology());

  BasisValues bfs(4);
  std::array<Go::BasisDerivs2,3> spline;
  for (int d = 0; d < 3; ++d)
    b.getBasis(d+1)->computeBasis(par[0],par[1],par[2],spline[d]);
  MxFiniteElement fe({spline[0].basisValues.size(),
                      spline[1].basisValues.size(),
                      spline[2].basisValues.size()});
  for (int d = 0; d < 3; ++d)
    SplineUtils::extractBasis(spline[d], fe.basis(d+1),
                              bfs[d].dNdu, bfs[d].d2Ndu2);
  bfs.back().N = N;
  bfs.back().dNdu = dNdu;
  bfs.back().d2Ndu2 = d2Ndu2;

  Matrix X, Ji, dNdX;
  p.getElementCoordinates(X, 1);
  fe.detJxW = utl::Jacobian(Ji, dNdX, X, dNdu, true);
  fe.piolaMapping(Ji, X, bfs, !covariant, covariant);
  REQUIRE_FALSE(fe.piolaHessian(Ji, X, bfs, !covariant, covariant));
}


namespace {

/*!
  \brief Integrand comparing the Piola mapped second derivatives of the
  integration loop with those evaluated directly at the same point.
  \details The functions of an LR patch are not ordered as those of the
  tensor product patch of the direct evaluation, so with \a permuted set,
  each function is identified by its mapped values and first derivatives.
*/

class PiolaHessianChecker : public IntegrandBase
{
public:
  //! \brief Direct evaluation at given parameters.
  using Eval = std::function<MxFiniteElement(const RealArray&)>;

  //! \brief The constructor sets the direct evaluation.
  PiolaHessianChecker(unsigned short dim, const Eval& ev, bool co,
                      bool perm = false)
    : IntegrandBase(dim), eval(ev), covariant(co), permuted(perm) {}

  //! \brief Asks for the second derivatives of the mapping.
  int getIntegrandType() const override
  {
    return SECOND_DERIVATIVES | (covariant ? COVARIANT : CONTRAVARIANT);
  }

  using IntegrandBase::evalIntMx;
  //! \brief Compares the second derivatives at the integration point.
  bool evalIntMx(LocalIntegral&, const MxFiniteElement& fe,
                 const Vec3&) const override
  {
    RealArray par{fe.u, fe.v};
    if (nsd == 3)
      par.push_back(fe.w);
    const MxFiniteElement ref = eval(par);
    const MxFiniteElement::PiolaBasis& P = covariant ? fe.P_co : fe.P_contra;
    const MxFiniteElement::PiolaBasis& R = covariant ? ref.P_co : ref.P_contra;
#pragma omp critical
    {
      REQUIRE(P.d2NdX2.rows() == size_t(nsd*nsd*nsd));
      REQUIRE(P.d2NdX2.rows() == R.d2NdX2.rows());
      REQUIRE(P.d2NdX2.cols() == R.d2NdX2.cols());
      std::vector<bool> used(R.N.cols(), false);
      for (size_t k = 1; k <= P.N.cols(); ++k) {
        size_t m = k;
        if (permuted) {
          // The one function of the direct evaluation with the same
          // mapped values and first derivatives
          auto same = [](const Matrix& A, size_t i, const Matrix& B, size_t j)
          {
            for (size_t r = 1; r <= A.rows(); ++r)
              if (std::fabs(A(r,i) - B(r,j)) > 1e-10)
                return false;
            return true;
          };
          m = 0;
          for (size_t j = 1; j <= R.N.cols(); ++j)
            if (same(P.N,k,R.N,j) && same(P.dNdX,k,R.dNdX,j)) {
              REQUIRE(m == 0);
              m = j;
            }
          REQUIRE(m > 0);
        }
        REQUIRE_FALSE(used[m-1]);
        used[m-1] = true;
        for (size_t r = 1; r <= P.d2NdX2.rows(); ++r)
          REQUIRE_THAT(P.d2NdX2(r,k), WithinAbs(R.d2NdX2(r,m), 1e-9));
      }
      ++count;
    }
    return true;
  }

  mutable size_t count = 0; //!< Number of integration points checked

private:
  Eval eval;      //!< Direct evaluation
  bool covariant; //!< If \e true, check the covariant mapping
  bool permuted;  //!< If \e true, the functions may be in another order
};


//! \brief Runs the integration loop of a mixed patch with the checker.
void integrateHessian (ASMbase& pch, PiolaHessianChecker& itg)
{
  GlobalIntegral dummy;
  pch.generateThreadGroups(itg,true,false);
  REQUIRE(pch.integrate(itg,dummy,TimeDomain()));
  REQUIRE(itg.count > 0);
}

}


TEST_CASE("TestPiolaMapping.HessianIntegrate2D")
{
  // The integration loop of a single element mixed patch on the bicubic
  // geometry, the mapping of which needs its third derivatives
  const bool covariant = GENERATE(false, true);
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();

  ASMs2D p;
  std::stringstream g2(spline2D_cubic);
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs2Dmx b(2, {1,1,1});
  std::stringstream g2b(spline2D_cubic);
  REQUIRE(b.read(g2b));
  REQUIRE(b.generateFEMTopology());

  PiolaHessianChecker itg(2, [&p,&b,covariant](const RealArray& par)
                          {
                            Matrix J;
                            return hessian2D(p, b, par, covariant, J);
                          }, covariant);
  integrateHessian(b, itg);
}


TEST_CASE("TestPiolaMapping.HessianIntegrate3D")
{
  // The integration loop of a single element mixed patch on the
  // tricubic geometry, the mapping of which needs its third derivatives
  const bool covariant = GENERATE(false, true);
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();

  ASMs3D p;
  std::stringstream g3(spline3D);
  REQUIRE(p.read(g3));
  REQUIRE(p.generateFEMTopology());

  ASMs3Dmx b({1,1,1});
  std::stringstream g3b(spline3D);
  REQUIRE(b.read(g3b));
  REQUIRE(b.generateFEMTopology());

  PiolaHessianChecker itg(3, [&p,&b,covariant](const RealArray& par)
                          {
                            Matrix J;
                            return hessian3D(p, b, par, covariant, J);
                          }, covariant);
  integrateHessian(b, itg);
}


#ifdef HAS_LRSPLINE
TEST_CASE("TestPiolaMapping.HessianIntegrateLR2D")
{
  // The integration loop of the LR patch of the bicubic geometry,
  // against the direct evaluation of the tensor product patch
  const bool covariant = GENERATE(false, true);
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();

  ASMs2D p;
  std::stringstream g2(spline2D_cubic);
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  ASMs2Dmx b(2, {1,1,1});
  std::stringstream g2b(spline2D_cubic);
  REQUIRE(b.read(g2b));
  REQUIRE(b.generateFEMTopology());

  ASMu2Dmx lr(2, {1,1,1});
  std::stringstream g2u(spline2D_cubic);
  REQUIRE(lr.read(g2u));
  REQUIRE(lr.generateFEMTopology());

  PiolaHessianChecker itg(2, [&p,&b,covariant](const RealArray& par)
                          {
                            Matrix J;
                            return hessian2D(p, b, par, covariant, J);
                          }, covariant, true);
  integrateHessian(lr, itg);
}


TEST_CASE("TestPiolaMapping.HessianIntegrateLR3D")
{
  // The integration loop of the LR patch of the tricubic geometry,
  // against the direct evaluation of the tensor product patch
  const bool covariant = GENERATE(false, true);
  ASMmxBase::Type = covariant ? ASMmxBase::CURL_COMPATIBLE
                              : ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();

  ASMs3D p;
  std::stringstream g3(spline3D);
  REQUIRE(p.read(g3));
  REQUIRE(p.generateFEMTopology());

  ASMs3Dmx b({1,1,1});
  std::stringstream g3b(spline3D);
  REQUIRE(b.read(g3b));
  REQUIRE(b.generateFEMTopology());

  ASMu3Dmx lr({1,1,1});
  std::stringstream g3u(spline3D);
  REQUIRE(lr.read(g3u));
  REQUIRE(lr.generateFEMTopology());

  PiolaHessianChecker itg(3, [&p,&b,covariant](const RealArray& par)
                          {
                            Matrix J;
                            return hessian3D(p, b, par, covariant, J);
                          }, covariant, true);
  integrateHessian(lr, itg);
}
#endif
