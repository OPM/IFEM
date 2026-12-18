//==============================================================================
//!
//! \file TestASMu3D.C
//!
//! \date Jul 14 2016
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for driver for assembly of unstructured 3D spline FE models.
//!
//==============================================================================

#include "ASMuCube.h"
#include "ASMuTrap3.h"
#include "ASMs3D.h"
#include "Functions.h"
#include "GaussQuadrature.h"
#include "GlobalIntegral.h"
#include "LaplacianIntegrand.h"
#include "MPC.h"
#include "TimeDomain.h"
#include "Vec3Oper.h"
#include "Test/IntegrationPointCounter.h"

#include "Catch2Support.h"

#include "Test/ASM3DTests.h"

#include <LRSpline/LRSplineVolume.h>

#include <functional>
#include <numeric>
#include <sstream>


TEST_CASE("TestASMu3D.SecondDerivatives")
{
  // A curved volume, as a tensor-product and as an LR B-spline patch,
  // which then have the same second derivatives
  const char* g2 = "700 1 0 0\n3 0\n"
                   "3 2\n0 0 0.4 1 1\n"
                   "3 3\n0 0 0 1 1 1\n"
                   "2 2\n0 0 1 1\n"
                   "0 0 0\n0.5 0.1 0\n1 0 0\n"
                   "0 0.5 0.1\n0.4 0.6 0\n1 0.5 0\n"
                   "0 1 0\n0.5 1 0\n1 1.1 0\n"
                   "0 0 1\n0.5 0 1\n1 0 1.1\n"
                   "0 0.5 1\n0.5 0.5 1\n1 0.5 1\n"
                   "0.1 1 1\n0.5 1 1\n1 1 1\n";
  ASMs3D spch(1);
  ASMu3D upch(1);
  for (ASMbase* pch : {static_cast<ASMbase*>(&spch), static_cast<ASMbase*>(&upch)})
  {
    std::istringstream is(g2);
    REQUIRE(pch->read(is));
    ASMbase::resetNumbering();
    REQUIRE(pch->generateFEMTopology());
  }

  // The integral of the square of the Laplacian of a field
  LaplacianIntegrand sitg(spch), uitg(upch);
  GlobalIntegral dummy;
  static_cast<ASMbase&>(spch).generateThreadGroups(sitg,true,false);
  static_cast<ASMbase&>(upch).generateThreadGroups(uitg,true,false);
  REQUIRE(spch.integrate(sitg,dummy,TimeDomain()));
  REQUIRE(upch.integrate(uitg,dummy,TimeDomain()));
  CHECK_THAT(uitg.result, WithinRel(sitg.result, 1e-12));

  // The second derivatives of the field at some points
  RealArray gpar[3] = {{0.1, 0.35, 0.6, 0.9}, {0.2, 0.5, 0.75, 0.95},
                       {0.3, 0.15, 0.85, 0.5}};
  Vector ssol(spch.getNoNodes()), usol(upch.getNoNodes());
  for (size_t i = 1; i <= ssol.size(); i++)
  {
    const Vec3 X = spch.getCoord(i);
    ssol(i) = std::sin(X.x) + X.x*X.y*X.y + X.y*X.z;
  }
  for (size_t i = 1; i <= usol.size(); i++)
  {
    const Vec3 X = upch.getCoord(i);
    usol(i) = std::sin(X.x) + X.x*X.y*X.y + X.y*X.z;
  }
  Matrix sder, uder;
  REQUIRE(spch.evalSolution(sder,ssol,gpar,false,2));
  REQUIRE(upch.evalSolution(uder,usol,gpar,false,2));
  REQUIRE(uder.rows() == sder.rows());
  REQUIRE(uder.cols() == sder.cols());
  for (size_t i = 1; i <= sder.rows(); i++)
    for (size_t j = 1; j <= sder.cols(); j++)
      CHECK_THAT(uder(i,j), WithinAbs(sder(i,j), 1e-10));
}


namespace {

//! \brief LR volume patch with its basis evaluation accessible.
class ASMu3DBasis : public ASMu3D
{
public:
  //! \brief The constructor forwards to the parent class.
  explicit ASMu3DBasis(unsigned char n_f) : ASMu3D(n_f) {}
  using ASMu3D::evaluateBasis;
};

}


TEST_CASE("TestASMu3D.ThirdDerivatives")
{
  // The third derivatives of a curved volume against central
  // differences of its second derivatives
  const char* g2 = "700 1 0 0\n3 0\n"
                   "4 3\n0 0 0 0.4 1 1 1\n"
                   "3 3\n0 0 0 1 1 1\n"
                   "2 2\n0 0 1 1\n"
                   "0 0 0\n0.3 0.1 0\n0.7 -0.1 0\n1 0 0\n"
                   "0 0.5 0.1\n0.4 0.6 0\n0.6 0.4 0.1\n1 0.5 0\n"
                   "0 1 0\n0.3 1 0\n0.7 1.1 0\n1 1.1 0\n"
                   "0 0 1\n0.3 0 1\n0.6 0.1 1\n1 0 1.1\n"
                   "0 0.5 1\n0.3 0.5 1\n0.7 0.6 1.1\n1 0.5 1\n"
                   "0.1 1 1\n0.4 1 1\n0.6 0.9 1\n1 1 1\n";
  ASMu3DBasis pch(1);
  std::istringstream is(g2);
  REQUIRE(pch.read(is));
  ASMbase::resetNumbering();
  REQUIRE(pch.generateFEMTopology());

  const RealArray par = GENERATE(RealArray{0.1, 0.2, 0.3},
                                 RealArray{0.7, 0.4, 0.9});
  const int iel = pch.getBasis()->getElementContaining(par);
  REQUIRE(iel >= 0);
  Vector N;
  Matrix dNdu;
  Matrix3D d2Ndu2;
  Matrix4D d3Ndu3;
  pch.evaluateBasis(iel, par[0], par[1], par[2], N, dNdu, d2Ndu2, d3Ndu3);
  REQUIRE(d3Ndu3.dim(1) == N.size());

  double dmax = 0.0;
  constexpr double h = 1e-5;
  for (size_t c = 1; c <= 3; ++c) {
    RealArray parP(par), parM(par);
    parP[c-1] += h;
    parM[c-1] -= h;
    Matrix3D d2P, d2M;
    pch.evaluateBasis(iel, parP[0], parP[1], parP[2], N, dNdu, d2P);
    pch.evaluateBasis(iel, parM[0], parM[1], parM[2], N, dNdu, d2M);
    for (size_t n = 1; n <= N.size(); ++n)
      for (size_t a = 1; a <= 3; ++a)
        for (size_t b = 1; b <= 3; ++b) {
          REQUIRE_THAT(d3Ndu3(n,a,b,c),
                       WithinAbs((d2P(n,a,b) - d2M(n,a,b)) / (2.0*h), 1e-5));
          dmax = std::max(dmax, std::fabs(d3Ndu3(n,a,b,c)));
        }
  }
  REQUIRE(dmax > 1.0);
}


TEST_CASE("TestASMu3D.BoundaryElements")
{
  ASM3DTests<ASMuCube>::BoundaryElements();
}


TEST_CASE("TestASMu3D.BoundaryNodes")
{
  using Func = std::function<int(int,int)>;
  const auto ref = std::array{
    Func{[](int i, int j) { return 1+4*(4*j+i); }},
    Func{[](int i, int j) { return 2+4*(4*j+i); }},
    Func{[](int i, int j) { return 16*j+i+1; }},
    Func{[](int i, int j) { return 5+16*j+i; }},
    Func{[](int i, int j) { return 4*j+i+1; }},
    Func{[](int i, int j) { return 17+4*j+i; }},
  };

  ASM3DTests<ASMuCube>::BoundaryNodes(ref);
}


TEST_CASE("TestASMu3D.Connect")
{
  ASM3DTests<ASMuCube>::Connect(ASM::LRSpline);
}


TEST_CASE("TestASMu3D.ConnectUneven")
{
  ASM3DTests<ASMuCube>::ConnectUneven(ASM::LRSpline);
}


TEST_CASE("TestASMu3D.ConstrainFace")
{
  ASM3DTests<ASMuCube>::ConstrainFace();
}


TEST_CASE("TestASMu3D.ConstrainFaceScalar")
{
  // A scalar condition on several DOFs gives them all the fitted value
  MPCLess::compareSlaveDofOnly = true;
  ASMbase::resetNumbering();
  ASMuCube pch(3);
  REQUIRE(pch.uniformRefine(1,1));
  REQUIRE(pch.uniformRefine(2,1));
  REQUIRE(pch.generateFEMTopology());
  pch.constrainFace(-1,ASM::CLOSED,123,2);

  LinearYFunc f(2.0,1.0);
  const std::map<int,RealFunc*> func{{2,&f}};
  REQUIRE(pch.updateDirichlet(func,std::map<int,VecFunc*>(),0.0,nullptr,false));

  IntVec nodes;
  static_cast<const ASMbase&>(pch).getBoundaryNodes(1,nodes,1,1,-1,false);
  REQUIRE(nodes.size() == 9);
  for (int node : nodes)
    for (int dof = 1; dof <= 3; dof++)
    {
      INFO("node " << node << " dof " << dof);
      const MPC* mpc = pch.findMPC(node,dof);
      REQUIRE(mpc);
      CHECK_THAT(mpc->getSlave().coeff, WithinAbs(f(pch.getCoord(node)), 1e-12));
    }
}


TEST_CASE("TestASMu3D.ConstrainFaceHalfOpen")
{
  // A face gives up the sides its closure names, a side of it being an edge
  // of the volume it runs into. The two parameter directions of the face
  // are named in their own order, and each of them has two ends.
  auto&& fixedDofs = [](ASM::Closure closure)
  {
    ASMbase::resetNumbering();
    ASMuCube pch(1);
    REQUIRE(pch.uniformRefine(1,1));
    REQUIRE(pch.uniformRefine(2,1));
    REQUIRE(pch.generateFEMTopology());
    pch.constrainFace(-1,closure,1,0,1);

    size_t fixed = 0;
    for (size_t i = 1; i <= pch.getNoNodes(); i++)
      if (pch.isFixed(pch.getNodeID(i),1))
        ++fixed;
    return fixed;
  };

  // Three functions along each side of the face, so a side costs it three
  // and the two sides of a direction leave a single row of them
  constexpr ASM::Closure openSecond = static_cast<ASM::Closure>(ASM::OPEN << 2);

  CHECK(fixedDofs(ASM::CLOSED) == 9);
  CHECK(fixedDofs(ASM::OPEN_START) == 6);
  CHECK(fixedDofs(ASM::OPEN_END) == 6);
  CHECK(fixedDofs(ASM::OPEN) == 3);
  CHECK(fixedDofs(openSecond) == 3);
  CHECK(fixedDofs(ASM::wholeBoundary(2)) == 1);
}


TEST_CASE("TestASMu3D.ConstrainFaceGivenUpSideKeepsTheNeighbour")
{
  // A side of a face it gives up belongs to whoever else asks for it. The
  // fit covers the whole face, so the sides it does not prescribe have to
  // be left out of the update of the fitted values as well.
  MPCLess::compareSlaveDofOnly = true;

  // The face of constant u runs v and then w, so its first direction
  // starts on the edge it shares with the face of constant v
  auto&& sharedEdgeValue = [](ASM::Closure closure)
  {
    ASMbase::resetNumbering();
    ASMuCube pch(1);
    REQUIRE(pch.uniformRefine(0,1));
    REQUIRE(pch.uniformRefine(1,1));
    REQUIRE(pch.uniformRefine(2,1));
    REQUIRE(pch.generateFEMTopology());

    pch.constrainFace(-2,ASM::CLOSED,1,2,1); // v = 0, which owns its boundary
    pch.constrainFace(-1,closure,1,3,1);     // u = 0, which may give it up

    LinearXFunc two(0.0,2.0);
    LinearYFunc five(0.0,5.0);
    REQUIRE(pch.updateDirichlet({{2,&two},{3,&five}},
                                std::map<int,VecFunc*>(),0.0,nullptr,false));

    // The edge the two faces share, bar the corners, which are interpolated
    std::vector<double> values;
    for (size_t n = 1; n <= pch.getNoNodes(); n++)
    {
      const Vec3 X = pch.getCoord(n);
      if (fabs(X.x) > 1.0e-12 || fabs(X.y) > 1.0e-12) continue;
      if (fabs(X.z) < 1.0e-12 || fabs(X.z-1.0) < 1.0e-12) continue;

      const MPC* mpc = pch.findMPC(pch.getNodeID(n),1);
      INFO("node " << n << " at " << X);
      REQUIRE(mpc);
      values.push_back(mpc->getSlave().coeff);
    }
    REQUIRE(!values.empty());
    return values;
  };

  SECTION("Given up")
    for (double v : sharedEdgeValue(ASM::OPEN_START))
      CHECK_THAT(v, WithinAbs(2.0,1.0e-12));

  SECTION("Kept")
    for (double v : sharedEdgeValue(ASM::OPEN_END))
      CHECK_THAT(v, WithinAbs(5.0,1.0e-12));
}


TEST_CASE("TestASMu3D.ElementConnectivities")
{
  const auto ref = std::array{
    std::array{1, 2, 4},
    std::array{0, 3, 5},
    std::array{3, 0, 6},
    std::array{2, 1, 7},
    std::array{5, 6, 0},
    std::array{4, 7, 1},
    std::array{7, 4, 2},
    std::array{6, 5, 3},
  };

  ASM3DTests<ASMuCube>::ElementConnectivities(ref);
}


TEST_CASE("TestASMu3D.ElmNodes")
{
  const auto ref = std::array{
    std::array{0,2,6,8,18,20,24,26},
    std::array{1,2,7,8,19,20,25,26},
    std::array{3,5,6,8,21,23,24,26},
    std::array{4,5,7,8,22,23,25,26},
    std::array{9,11,15,17,18,20,24,26},
    std::array{10,11,16,17,19,20,25,26},
    std::array{12,14,15,17,21,23,24,26},
    std::array{13,14,16,17,22,23,25,26},
  };
  const auto ref_proj = std::array{
    std::array{0,1,2,4,5,6,8,9,10,16,17,18,20,21,22,24,25,26,32,33,34,36,37,38,40,41,42},
    std::array{1,2,3,5,6,7,9,10,11,17,18,19,21,22,23,25,26,27,33,34,35,37,38,39,41,42,43},
    std::array{4,5,6,8,9,10,12,13,14,20,21,22,24,25,26,28,29,30,36,37,38,40,41,42,44,45,46},
    std::array{5,6,7,9,10,11,13,14,15,21,22,23,25,26,27,29,30,31,37,38,39,41,42,43,45,46,47},
    std::array{16,17,18,20,21,22,24,25,26,32,33,34,36,37,38,40,41,42,48,49,50,52,53,54,56,57,58},
    std::array{17,18,19,21,22,23,25,26,27,33,34,35,37,38,39,41,42,43,49,50,51,53,54,55,57,58,59},
    std::array{20,21,22,24,25,26,28,29,30,36,37,38,40,41,42,44,45,46,52,53,54,56,57,58,60,61,62},
    std::array{21,22,23,25,26,27,29,30,31,37,38,39,41,42,43,45,46,47,53,54,55,57,58,59,61,62,63},
  };

  ASM3DTests<ASMuCube>::ElmNodes(ref, ref_proj);
}


TEST_CASE("TestASMu3D.FaceCorners")
{
  ASM3DTests<ASMuCube>::FaceCorners();
}


TEST_CASE("TestASMu3D.FaceIntegrate")
{
  ASM3DTests<ASMuCube>::FaceIntegrate();
}


TEST_CASE("TestASMu3D.GetElementCorners")
{
  ASM3DTests<ASMuTrap3<ASMu3D>>::GetElementCorners();
}


TEST_CASE("TestASMu3D.TransferCtrlPtVars")
{
  // x*y*z + 0.5
  const auto orig_scalar = std::vector{
    0.0 * 0.0 * 0.0 + 0.5,
    1.0 * 0.0 * 0.0 + 0.5,
    0.0 * 1.0 * 0.0 + 0.5,
    1.0 * 1.0 * 0.0 + 0.5,
    0.0 * 0.0 * 1.0 + 0.5,
    1.0 * 0.0 * 1.0 + 0.5,
    0.0 * 1.0 * 1.0 + 0.5,
    1.0 * 1.0 * 1.0 + 0.5,
  };

  // x*y*z + 0.5, x*y*z - 0.5
  const auto orig_vec = std::vector{
    0.0 * 0.0 * 0.0 + 0.5,
    0.0 * 0.0 * 0.0 - 0.5,
    1.0 * 0.0 * 0.0 + 0.5,
    1.0 * 0.0 * 0.0 - 0.5,
    0.0 * 1.0 * 0.0 + 0.5,
    0.0 * 1.0 * 0.0 - 0.5,
    1.0 * 1.0 * 0.0 + 0.5,
    1.0 * 1.0 * 0.0 - 0.5,
    0.0 * 0.0 * 1.0 + 0.5,
    0.0 * 0.0 * 1.0 - 0.5,
    1.0 * 0.0 * 1.0 + 0.5,
    1.0 * 0.0 * 1.0 - 0.5,
    0.0 * 1.0 * 1.0 + 0.5,
    0.0 * 1.0 * 1.0 - 0.5,
    1.0 * 1.0 * 1.0 + 0.5,
    1.0 * 1.0 * 1.0 - 0.5,
  };

  ASMuCube pch;
  REQUIRE(pch.generateFEMTopology());

  const Real*  xi = GaussQuadrature::getCoord(2);
  for (size_t idx = 0; idx < 3; ++idx) {
    ASMuCube pchNew;
    REQUIRE(pchNew.uniformRefine(idx, 2));
    REQUIRE(pchNew.generateFEMTopology());
    RealArray new_scalar, new_vec;
    REQUIRE(pchNew.transferCntrlPtVars(pch.getBasis(), orig_scalar, new_scalar, 2, 1));
    REQUIRE(pchNew.transferCntrlPtVars(pch.getBasis(), orig_vec, new_vec, 2, 2));
    REQUIRE(new_scalar.size() == pchNew.getNoElms() * 8);
    REQUIRE(new_vec.size() == pchNew.getNoElms() * 8 * 2);

    size_t pt = 0;
    for (size_t iel = 1; iel <= pchNew.getNoElms(); ++iel) {
      std::array<RealArray, 3> uGP;
      LR::getGaussPointParameters(pchNew.getBasis(), uGP[0], 0, 2, iel, xi);
      LR::getGaussPointParameters(pchNew.getBasis(), uGP[1], 1, 2, iel, xi);
      LR::getGaussPointParameters(pchNew.getBasis(), uGP[2], 2, 2, iel, xi);
      for (size_t k = 0; k < 2; ++k)
        for (size_t j = 0; j < 2; ++j)
          for (size_t i = 0; i < 2; ++i, ++pt) {
            double prm[3] = {uGP[0][i], uGP[1][j], uGP[2][k]};
            Vec3 pos;
            pchNew.evalPoint(prm, nullptr, pos);
            REQUIRE_THAT(new_scalar[pt],  WithinRel(pos.x * pos.y * pos.z + 0.5));
            REQUIRE_THAT(new_vec[2*pt],   WithinRel(pos.x * pos.y * pos.z + 0.5));
            REQUIRE_THAT(new_vec[2*pt+1], WithinRel(pos.x * pos.y * pos.z - 0.5));
        }
    }
  }
}


TEST_CASE("TestASMu3D.TransferGaussPtVars")
{
  ASMuCube pch;
  REQUIRE(pch.generateFEMTopology());

  RealArray oldAr(3*3*3), newAr;
  const double* xi = GaussQuadrature::getCoord(3);
  size_t id[3];
  for (size_t idx = 0; idx < 3; ++idx) {
    ASMuCube pchNew;
    REQUIRE(pchNew.uniformRefine(idx,1));
    REQUIRE(pchNew.generateFEMTopology());
    for (id[2] = 0; id[2] < 3; ++id[2])
      for (id[1] = 0; id[1] < 3; ++id[1])
        for (id[0] = 0; id[0] < 3; ++id[0])
          oldAr[id[0]+(id[1]+id[2]*3)*3] = (1.0 + xi[id[idx]]) / 2.0;
    pchNew.transferGaussPtVars(pch.getBasis(1), oldAr, newAr, 3);
    size_t k = 0;
    for (size_t iEl = 0; iEl < 2; ++iEl)
      for (id[2] = 0; id[2] < 3; ++id[2])
        for (id[1] = 0; id[1] < 3; ++id[1])
          for (id[0] = 0; id[0] < 3; ++id[0], ++k)
            REQUIRE_THAT(newAr[k], WithinRel(0.5*iEl + 0.5*(xi[id[idx]] + 1.0) / 2.0));
  }
}


TEST_CASE("TestASMu3D.TransferGaussPtVarsN")
{
  const auto refAr = std::array{
    1.0,  1.0,  2.0,
    4.0,  4.0,  5.0,
    7.0,  7.0,  8.0,
    10.0, 10.0, 11.0,
    13.0, 13.0, 14.0,
    16.0, 16.0, 17.0,
    19.0, 19.0, 20.0,
    22.0, 22.0, 23.0,
    25.0, 25.0, 26.0,
    2.0,  3.0,  3.0,
    5.0,  6.0,  6.0,
    8.0,  9.0,  9.0,
    11.0, 12.0, 12.0,
    14.0, 15.0, 15.0,
    17.0, 18.0, 18.0,
    20.0, 21.0, 21.0,
    23.0, 24.0, 24.0,
    26.0, 27.0, 27.0,
  };

  ASMuCube pch, pchNew;
  REQUIRE(pch.generateFEMTopology());
  REQUIRE(pchNew.uniformRefine(0,1));
  REQUIRE(pchNew.generateFEMTopology());

  RealArray oldAr(3*3*3), newAr;
  std::iota(oldAr.begin(), oldAr.end(), 1);

  REQUIRE(pchNew.transferGaussPtVarsN(pch.getBasis(1), oldAr, newAr, 3));
  REQUIRE(refAr.size() == newAr.size());
  for (size_t i = 0; i < refAr.size(); ++i)
    REQUIRE_THAT(refAr[i], WithinRel(newAr[i]));
}


TEST_CASE("TestASMu3D.Write")
{
  ASM3DTests<ASMuCube>::Write(true);
}


TEST_CASE("TestASMu3D.QuadratureChange")
{
  checkQuadratureChange<ASMuCube>(3);
}
