//==============================================================================
//!
//! \file TestASMs3D.C
//!
//! \date Feb 14 2018
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for structured 3D spline FE models.
//!
//==============================================================================

#include "ASM3DTests.h"
#include "Functions.h"
#include "MPC.h"
#include "ASMCube.h"
#include "ASMTrap3.h"
#include "IntegrationPointCounter.h"

#include <GoTools/geometry/SplineSurface.h>
#include <GoTools/trivariate/SplineVolume.h>
#include <array>
#include <cmath>
#include <functional>

namespace {

class ASMdegenerate3D : public ASMs3D
{
public:
  ASMdegenerate3D(int iface, int iedge)
  {
    std::stringstream geo; // --- Xi ---    --- Eta ----    --- Zeta ---
    geo <<"700 1 0 0 3 0"<<" 2 2 0 0 1 1"<<" 2 2 0 0 1 1"<<" 2 2 0 0 1 1\n";
    auto&& defaultGeo = [&geo]() {
      geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
          <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
    };

    // Create a degenerated patch where face "iface"
    // is collapsed into the edge "iedge"
    switch (iface) {
    case 1:
      switch (iedge) {
      case 0:
        geo <<"0 0 0  3 0 0  0 0 0  3 1 0\n"
            <<"0 0 0  3 0 2  0 0 0  3 1 2\n";
        break;
      case 5:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 0 0  3 0 2  0 1 0  3 1 2\n";
        break;
      case 7:
        geo <<"0 0 2  3 0 0  0 1 2  3 1 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 9:
        geo <<"0 0 0  3 0 0  0 0 0  3 1 0\n"
            <<"0 0 2  3 0 2  0 0 2  3 1 2\n";
        break;
      case 11:
        geo <<"0 1 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 1 2  3 0 2  0 1 2  3 1 0\n";
        break;
      default:
        defaultGeo();
      }
      break;

    case 2:
      switch (iedge) {
      case 0:
        geo <<"0 0 0  3 0 0  0 1 0  3 0 0\n"
            <<"0 0 2  3 0 0  0 1 2  3 0 0\n";
        break;
      case 6:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 0 2  3 0 0  0 1 2  3 1 0\n";
        break;
      case 8:
        geo <<"0 0 0  3 0 2  0 1 0  3 1 2\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 10:
        geo <<"0 0 0  3 0 0  0 1 0  3 0 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 0 2\n";
        break;
      case 12:
        geo <<"0 0 0  3 1 0  0 1 0  3 1 0\n"
            <<"0 0 2  3 1 2  0 1 2  3 1 2\n";
        break;
      default:
        defaultGeo();
      }
      break;

    case 3:
      switch (iedge) {
      case 0:
        geo <<"0 0 0  0 0 0  0 1 0  3 1 0\n"
            <<"0 0 0  0 0 0  0 1 2  3 1 2\n";
        break;
      case 1:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 0 0  3 0 0  0 1 2  3 1 2\n";
        break;
      case 3:
        geo <<"0 0 2  3 0 2  0 1 0  3 1 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 9:
        geo <<"0 0 0  0 0 0  0 1 0  3 1 0\n"
            <<"0 0 2  0 0 2  0 1 2  3 1 2\n";
        break;
      case 10:
        geo <<"3 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"3 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      default:
        defaultGeo();
      }
      break;

    case 4:
      switch (iedge) {
      case 0:
        geo <<"0 0 0  3 0 0  0 1 0  0 1 0\n"
            <<"0 0 2  3 0 2  0 1 0  0 1 0\n";
        break;
      case 2:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 0 2  3 0 2  0 1 0  3 1 0\n";
        break;
      case 4:
        geo <<"0 0 0  3 0 0  0 1 2  3 1 2\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 11:
        geo <<"0 0 0  3 0 0  0 1 0  0 1 0\n"
            <<"0 0 2  3 0 2  0 1 2  0 1 2\n";
        break;
      case 12:
        geo <<"0 0 0  3 0 0  3 1 0  3 1 0\n"
            <<"0 0 2  3 0 2  3 1 2  3 1 2\n";
        break;
      default:
        defaultGeo();
      }
      break;

    case 5:
      switch (iedge) {
      case 0:
        geo <<"0 0 0  0 0 0  0 0 0  0 0 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 1:
        geo <<"0 0 0  3 0 0  0 0 0  3 0 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 2:
        geo <<"0 1 0  3 1 0  0 1 0  3 1 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 5:
        geo <<"0 0 0  0 0 0  0 1 0  0 1 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      case 6:
        geo <<"3 0 0  3 0 0  3 1 0  3 1 0\n"
            <<"0 0 2  3 0 2  0 1 2  3 1 2\n";
        break;
      default:
        defaultGeo();
      }
      break;

    case 6:
      switch (iedge) {
      case 0:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"1 0 2  1 0 2  1 0 2  1 0 2\n";
        break;
      case 3:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 0 2  3 0 2  0 0 2  3 0 2\n";
        break;
      case 4:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 1 2  3 1 2  0 1 2  3 1 2\n";
        break;
      case 7:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"0 0 2  0 0 2  0 1 2  0 1 2\n";
        break;
      case 8:
        geo <<"0 0 0  3 0 0  0 1 0  3 1 0\n"
            <<"3 0 2  3 0 2  3 1 2  3 1 2\n";
        break;
      default:
        defaultGeo();
      }
      break;

    default:
      defaultGeo();
      break;
    }
    REQUIRE(this->read(geo));
  }
};

}


TEST_CASE("TestASMs3D.BoundaryNodes")
{
  using Func = std::function<int(int,int)>;
  const auto ref = std::array{
    Func{[](int i, int j) { return 1+4*(4*j+i); }},
    Func{[](int i, int j) { return 4+4*(4*j+i); }},
    Func{[](int i, int j) { return 16*j+i+1; }},
    Func{[](int i, int j) { return 16*j+i+13; }},
    Func{[](int i, int j) { return 4*j+i+1; }},
    Func{[](int i, int j) { return 16*3+4*j+i+1; }},
  };

  ASM3DTests<ASMCube>::BoundaryNodes(ref);
}


TEST_CASE("TestASMs3D.BoundaryElements")
{
  ASM3DTests<ASMCube>::BoundaryElements();
}


TEST_CASE("TestASMs3D.Collapse")
{
  // Face-to-edge topology, see
  // https://github.com/OPM/IFEM/blob/master/doc/sim-input.pdf Figures 2 and 3.
  const auto faceTop = std::array{
      std::array{5, 7,  9, 11},
      std::array{6, 8, 10, 12},
      std::array{1, 3,  9, 10},
      std::array{2, 4, 11, 12},
      std::array{1, 2,  5,  6},
      std::array{3, 4,  7,  8},
  };

  for (int iface = 1; iface <= 6; iface++)
    for (int iedge = 0; iedge <= 12; iedge++)
    {
      ASMbase::resetNumbering();
      ASMdegenerate3D pch(iface,iedge);
      REQUIRE(pch.uniformRefine(0,4));
      REQUIRE(pch.uniformRefine(1,1));
      REQUIRE(pch.uniformRefine(2,3));
      REQUIRE(pch.generateFEMTopology());
      std::cout <<"Degenerating F"<< iface <<" onto E"<< iedge << std::endl;
#ifdef SP_DEBUG
      pch.write(std::cout,0);
#endif
      const std::array<int,4>& face = faceTop[iface-1];
      if (iedge == 0 || std::find(face.begin(),face.end(),iedge) != face.end())
        REQUIRE(pch.collapseFace(iface,iedge));
      else
        REQUIRE(!pch.collapseFace(iface,iedge));
    }
}


TEST_CASE("TestASMs3D.Connect")
{
  ASM3DTests<ASMCube>::Connect(ASM::Spline);
}


TEST_CASE("TestASMs3D.ConnectUneven")
{
  ASM3DTests<ASMCube>::ConnectUneven(ASM::Spline);
}


TEST_CASE("TestASMs3D.ConstrainEdge")
{
  ASM3DTests<ASMCube>::ConstrainEdge();
}


TEST_CASE("TestASMs3D.ConstrainEdgeLeftHanded")
{
  // The same cube, modelled the other way round. The patch walks its w
  // backwards to correct for that, and an end point a condition gives up
  // is still the one the model names
  ASM3DTests<ASMCubeLH>::ConstrainEdge();
}


TEST_CASE("TestASMs3D.ConstrainFaceHalfOpen")
{
  ASM3DTests<ASMCube>::ConstrainFaceHalfOpen();
}


TEST_CASE("TestASMs3D.ConstrainFaceHalfOpenLeftHanded")
{
  ASM3DTests<ASMCubeLH>::ConstrainFaceHalfOpen();
}


TEST_CASE("TestASMs3D.ConstrainFaceLocalHalfOpen")
{
  ASM3DTests<ASMCube>::ConstrainFaceLocalHalfOpen();
}


TEST_CASE("TestASMs3D.ConstrainFaceLocalHalfOpenLeftHanded")
{
  ASM3DTests<ASMCubeLH>::ConstrainFaceLocalHalfOpen();
}


TEST_CASE("TestASMs3D.ConstrainFace")
{
  ASM3DTests<ASMCube>::ConstrainFace();
}


TEST_CASE("TestASMs3D.ElementConnectivities")
{
  const auto ref = std::array{
    std::array{-1,  1, -1,  2, -1,  4},
    std::array{ 0, -1, -1,  3, -1,  5},
    std::array{-1,  3,  0, -1, -1,  6},
    std::array{ 2, -1,  1, -1, -1,  7},
    std::array{-1,  5, -1,  6,  0, -1},
    std::array{ 4, -1, -1,  7,  1, -1},
    std::array{-1,  7,  4, -1,  2, -1},
    std::array{ 6, -1,  5, -1,  3, -1},
  };

  ASM3DTests<ASMCube>::ElementConnectivities(ref);
}


TEST_CASE("TestASMs3D.ElmNodes")
{
  const auto ref = std::array{
    std::array{0,1,3,4,9,10,12,13},
    std::array{1,2,4,5,10,11,13,14},
    std::array{3,4,6,7,12,13,15,16},
    std::array{4,5,7,8,13,14,16,17},
    std::array{9,10,12,13,18,19,21,22},
    std::array{10,11,13,14,19,20,22,23},
    std::array{12,13,15,16,21,22,24,25},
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

  ASM3DTests<ASMCube>::ElmNodes(ref, ref_proj);
}


TEST_CASE("TestASMs3D.FaceCorners")
{
  ASM3DTests<ASMCube>::FaceCorners();
}


TEST_CASE("TestASMs3D.FaceIntegrate")
{
  ASM3DTests<ASMCube>::FaceIntegrate();
}


TEST_CASE("TestASMs3D.GetElementCorners")
{
  ASM3DTests<ASMTrap3<ASMs3D>>::GetElementCorners();
}


TEST_CASE("TestASMs3D.Write")
{
  ASM3DTests<ASMCube>::Write(false);
}


TEST_CASE("TestASMs3D.ConstrainFaceLocal")
{
  // A linear function of x, prescribed in local axes on a face, is reproduced
  // by the projection in each node, and not only in the first one
  MPCLess::compareSlaveDofOnly = true;
  ASMbase::resetNumbering();
  ASMCube pch;
  REQUIRE(pch.uniformRefine(0,2));
  REQUIRE(pch.uniformRefine(1,2));
  REQUIRE(pch.uniformRefine(2,2));
  REQUIRE(pch.generateFEMTopology());
  const size_t nnod = pch.getNoNodes();
  REQUIRE(pch.constrainFaceLocal(-3,ASM::CLOSED,1,2,true) == 16);

  LinearXFunc f(1.0);
  REQUIRE(pch.updateDirichlet({{2,&f}},std::map<int,VecFunc*>(),0.0,nullptr,false));
  IntVec prescribed;
  for (size_t n = nnod+1; n <= pch.getNoNodes(); n++)
    if (const MPC* mpc = pch.findMPC(pch.getNodeID(n),1); mpc && mpc->getNoMaster() == 0)
    {
      INFO("node " << n << " at " << pch.getCoord(n));
      CHECK_THAT(mpc->getSlave().coeff, WithinAbs(pch.getCoord(n).x, 1e-12));
      prescribed.push_back(n);
    }
  REQUIRE(prescribed.size() == 16);
}


TEST_CASE("TestASMs3D.PairedDirection")
{
  // Faces 1 and 2 hold u constant, 3 and 4 hold v, 5 and 6 hold w. Patches
  // meeting at opposite ends of their boxes run that parameter the same way
  for (int face = 1; face <= 6; face++)
  {
    const int dir = (face+1)/2;
    const int facing = face%2 ? face+1 : face-1;
    REQUIRE(ASMbase::pairedDirection(face,facing,0,dir) == dir);
    REQUIRE(ASMbase::pairedDirection(face,face,0,dir) == -dir);
  }

  // A face of constant u has v and w along it, in that order. Without the
  // swap each pairs with the same parameter of the neighbour, and the two
  // digits of the orientation reverse the first and the second
  REQUIRE(ASMbase::pairedDirection(2,1,0,2) ==  2);
  REQUIRE(ASMbase::pairedDirection(2,1,0,3) ==  3);
  REQUIRE(ASMbase::pairedDirection(2,1,2,2) == -2);
  REQUIRE(ASMbase::pairedDirection(2,1,2,3) ==  3);
  REQUIRE(ASMbase::pairedDirection(2,1,1,2) ==  2);
  REQUIRE(ASMbase::pairedDirection(2,1,1,3) == -3);

  // The swap pairs each with the other one, which is a tie this patch
  // cannot make: the bases are one per parameter and a connection ties a
  // basis to the basis of the same number
  REQUIRE(ASMbase::pairedDirection(2,1,4,2) ==  3);
  REQUIRE(ASMbase::pairedDirection(2,1,4,3) ==  2);

  // A face of constant v has u and w along it, and one of constant w has u
  // and v, the normal never being among them
  REQUIRE(ASMbase::pairedDirection(4,3,0,1) == 1);
  REQUIRE(ASMbase::pairedDirection(4,3,0,3) == 3);
  REQUIRE(ASMbase::pairedDirection(6,5,0,1) == 1);
  REQUIRE(ASMbase::pairedDirection(6,5,0,2) == 2);

  // Half a turn about the y axis: the second patch meets the interface at
  // the same end of its box, with the first and third parameters reversed
  REQUIRE(ASMbase::pairedDirection(2,2,1,1) == -1);
  REQUIRE(ASMbase::pairedDirection(2,2,1,2) ==  2);
  REQUIRE(ASMbase::pairedDirection(2,2,1,3) == -3);
}


TEST_CASE("TestASMs3D.QuadratureChange")
{
  checkQuadratureChange<ASMCube>(3);
}


TEST_CASE("TestASMs3D.ThirdDerivatives")
{
  // The tensor product third derivatives of a curved volume, against the
  // lower ones of GoTools, and central differences of the second ones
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
  ASMs3D p;
  std::stringstream g3(g2);
  REQUIRE(p.read(g3));
  REQUIRE(p.generateFEMTopology());

  const RealArray par = GENERATE(RealArray{0.1, 0.2, 0.3},
                                 RealArray{0.7, 0.4, 0.9});
  Vector N, N2;
  Matrix dNdu, dNdu2;
  Matrix3D d2Ndu2, d2Ndu22;
  Matrix4D d3Ndu3;
  p.extractBasis(par[0], par[1], par[2], N, dNdu, d2Ndu2, d3Ndu3);
  p.extractBasis(par[0], par[1], par[2], N2, dNdu2, d2Ndu22);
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

  double dmax = 0.0;
  constexpr double h = 1e-5;
  for (size_t c = 1; c <= 3; ++c) {
    RealArray parP(par), parM(par);
    parP[c-1] += h;
    parM[c-1] -= h;
    Matrix3D d2P, d2M;
    p.extractBasis(parP[0], parP[1], parP[2], N2, dNdu2, d2P);
    p.extractBasis(parM[0], parM[1], parM[2], N2, dNdu2, d2M);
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


TEST_CASE("TestASMs3D.ThirdDerivativesRational")
{
  // The third derivatives of a rational volume with interior knots,
  // against the lower ones of GoTools, and differences of the second ones
  const RealArray ku{0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0};
  const RealArray kv{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
  const RealArray kw{0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0};
  RealArray coefs;
  for (int k = 0; k < 5; ++k)
    for (int j = 0; j < 3; ++j)
      for (int i = 0; i < 4; ++i) {
        const int idx = i + 4*(j + 3*k);
        const double wgt = 1.0 + 0.4*std::sin(1.7*idx);
        coefs.insert(coefs.end(), {wgt*(i/3.0 + 0.05*std::cos(idx)),
                                   wgt*(j/2.0 + 0.1*i*k/12.0),
                                   wgt*(k/4.0 + 0.03*j), wgt});
      }
  Go::SplineVolume vol(4, 3, 5, 3, 3, 4, ku.begin(), kv.begin(), kw.begin(),
                       coefs.begin(), 3, true);
  std::stringstream g2;
  vol.writeStandardHeader(g2);
  vol.write(g2);
  ASMs3D p;
  REQUIRE(p.read(g2));
  REQUIRE(p.generateFEMTopology());

  // At the interior knots of u and w, from the left and the right
  const auto [par, fromRight] =
    GENERATE(std::make_pair(RealArray{0.3, 0.2, 0.7}, true),
             std::make_pair(RealArray{0.5, 0.6, 0.4}, true),
             std::make_pair(RealArray{0.5, 0.6, 0.4}, false));
  Vector N, N2;
  Matrix dNdu, dNdu2;
  Matrix3D d2Ndu2, d2Ndu22;
  Matrix4D d3Ndu3;
  p.extractBasis(par[0], par[1], par[2], N, dNdu, d2Ndu2, d3Ndu3, fromRight);
  p.extractBasis(par[0], par[1], par[2], N2, dNdu2, d2Ndu22, fromRight);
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

  // One-sided differences into the knot span that is evaluated
  constexpr double h = 1e-6;
  const double s = fromRight ? h : -h;
  double dmax = 0.0;
  for (size_t c = 1; c <= 3; ++c) {
    RealArray parH(par);
    parH[c-1] += s;
    Matrix3D d2H;
    p.extractBasis(parH[0], parH[1], parH[2], N2, dNdu2, d2H, fromRight);
    for (size_t n = 1; n <= N.size(); ++n)
      for (size_t a = 1; a <= 3; ++a)
        for (size_t b = 1; b <= 3; ++b) {
          REQUIRE_THAT(d3Ndu3(n,a,b,c),
                       WithinAbs((d2H(n,a,b) - d2Ndu2(n,a,b)) / s, 1e-3));
          dmax = std::max(dmax, std::fabs(d3Ndu3(n,a,b,c)));
        }
  }
  REQUIRE(dmax > 1.0);
}
