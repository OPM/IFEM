//==============================================================================
//!
//! \file TestASMu2Dmx.C
//!
//! \date Aug 25 2023
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for structured 2D mixed LR spline FE models.
//!
//==============================================================================

#include "ASMmxBase.h"
#include "ASMumxTests.h"
#include "ASMuSquare.h"

#include "Test/ASM2DmxTests.h"

#include "Catch2Support.h"
#include "ExprFunctions.h"
#include "IntegrandBase.h"

#include "LRSpline/Basisfunction.h"
#include "LRSpline/LRSplineSurface.h"

#include <sstream>


namespace {

// formatting matches write routine, do not change
const char* squareTH_1 =
  "# LRSPLINE SURFACE\n"
  "#\tp1\tp2\tNbasis\tNline\tNel\tdim\trat\n"
  "\t3\t3\t25\t6\t4\t2\t0\n"
  "# Basis functions:\n"
  "0: [0 0 0 0.5 ] x [0 0 0 0.5 ] 0 0 (1)\n"
  "1: [0.5 1 1 1 ] x [0 0 0 0.5 ] 1 0 (1)\n"
  "2: [0.5 0.5 1 1 ] x [0 0 0 0.5 ] 0.75 0 (1)\n"
  "3: [0 0 0.5 0.5 ] x [0 0 0 0.5 ] 0.25 0 (1)\n"
  "4: [0 0.5 0.5 1 ] x [0 0 0 0.5 ] 0.5 0 (1)\n"
  "5: [0 0 0 0.5 ] x [0.5 1 1 1 ] 0 1 (1)\n"
  "6: [0.5 1 1 1 ] x [0.5 1 1 1 ] 1 1 (1)\n"
  "7: [0.5 0.5 1 1 ] x [0.5 1 1 1 ] 0.75 1 (1)\n"
  "8: [0 0 0.5 0.5 ] x [0.5 1 1 1 ] 0.25 1 (1)\n"
  "9: [0 0.5 0.5 1 ] x [0.5 1 1 1 ] 0.5 1 (1)\n"
  "10: [0 0 0 0.5 ] x [0.5 0.5 1 1 ] 0 0.75 (1)\n"
  "11: [0.5 1 1 1 ] x [0.5 0.5 1 1 ] 1 0.75 (1)\n"
  "12: [0.5 0.5 1 1 ] x [0.5 0.5 1 1 ] 0.75 0.75 (1)\n"
  "13: [0 0 0.5 0.5 ] x [0.5 0.5 1 1 ] 0.25 0.75 (1)\n"
  "14: [0 0.5 0.5 1 ] x [0.5 0.5 1 1 ] 0.5 0.75 (1)\n"
  "15: [0 0 0 0.5 ] x [0 0 0.5 0.5 ] 0 0.25 (1)\n"
  "16: [0.5 1 1 1 ] x [0 0 0.5 0.5 ] 1 0.25 (1)\n"
  "17: [0.5 0.5 1 1 ] x [0 0 0.5 0.5 ] 0.75 0.25 (1)\n"
  "18: [0 0 0.5 0.5 ] x [0 0 0.5 0.5 ] 0.25 0.25 (1)\n"
  "19: [0 0.5 0.5 1 ] x [0 0 0.5 0.5 ] 0.5 0.25 (1)\n"
  "20: [0 0 0 0.5 ] x [0 0.5 0.5 1 ] 0 0.5 (1)\n"
  "21: [0.5 1 1 1 ] x [0 0.5 0.5 1 ] 1 0.5 (1)\n"
  "22: [0.5 0.5 1 1 ] x [0 0.5 0.5 1 ] 0.75 0.5 (1)\n"
  "23: [0 0 0.5 0.5 ] x [0 0.5 0.5 1 ] 0.25 0.5 (1)\n"
  "24: [0 0.5 0.5 1 ] x [0 0.5 0.5 1 ] 0.5 0.5 (1)\n"
  "# Mesh lines:\n"
  "0 x [0, 1] (3)\n"
  "0.5 x [0, 1] (2)\n"
  "1 x [0, 1] (3)\n"
  "[0, 1] x 0 (3)\n"
  "[0, 1] x 0.5 (2)\n"
  "[0, 1] x 1 (3)\n"
  "# Elements:\n"
  "0 [2] : (0, 0) x (0.5, 0.5)    {0, 3, 4, 15, 18, 19, 20, 23, 24}\n"
  "1 [2] : (0.5, 0) x (1, 0.5)    {1, 2, 4, 16, 17, 19, 21, 22, 24}\n"
  "2 [2] : (0, 0.5) x (0.5, 1)    {5, 8, 9, 10, 13, 14, 20, 23, 24}\n"
  "3 [2] : (0.5, 0.5) x (1, 1)    {6, 7, 9, 11, 12, 14, 21, 22, 24}\n";

// formatting matches write routine, do not change
const char* squareTH_2 =
  "# LRSPLINE SURFACE\n"
  "#\tp1\tp2\tNbasis\tNline\tNel\tdim\trat\n"
  "\t2\t2\t9\t6\t4\t2\t0\n"
  "# Basis functions:\n"
  "0: [0 0 0.5 ] x [0 0 0.5 ] 0 0 (1)\n"
  "1: [0.5 1 1 ] x [0 0 0.5 ] 1 0 (1)\n"
  "2: [0 0.5 1 ] x [0 0 0.5 ] 0.5 0 (1)\n"
  "3: [0 0 0.5 ] x [0.5 1 1 ] 0 1 (1)\n"
  "4: [0.5 1 1 ] x [0.5 1 1 ] 1 1 (1)\n"
  "5: [0 0.5 1 ] x [0.5 1 1 ] 0.5 1 (1)\n"
  "6: [0 0 0.5 ] x [0 0.5 1 ] 0 0.5 (1)\n"
  "7: [0.5 1 1 ] x [0 0.5 1 ] 1 0.5 (1)\n"
  "8: [0 0.5 1 ] x [0 0.5 1 ] 0.5 0.5 (1)\n"
  "# Mesh lines:\n"
  "0 x [0, 1] (2)\n"
  "0.5 x [0, 1] (1)\n"
  "1 x [0, 1] (2)\n"
  "[0, 1] x 0 (2)\n"
  "[0, 1] x 0.5 (1)\n"
  "[0, 1] x 1 (2)\n"
  "# Elements:\n"
  "0 [2] : (0, 0) x (0.5, 0.5)    {0, 2, 6, 8}\n"
  "1 [2] : (0.5, 0) x (1, 0.5)    {1, 2, 7, 8}\n"
  "2 [2] : (0, 0.5) x (0.5, 1)    {3, 5, 6, 8}\n"
  "3 [2] : (0.5, 0.5) x (1, 1)    {4, 5, 7, 8}\n";

const char* squareTH_p =
  "# LRSPLINE SURFACE\n"
  "#\tp1\tp2\tNbasis\tNline\tNel\tdim\trat\n"
  "\t3\t3\t16\t6\t4\t2\t0\n"
  "# Basis functions:\n"
  "0: [0 0 0 0.5 ] x [0 0 0 0.5 ] 0 0 (1)\n"
  "1: [0.5 1 1 1 ] x [0 0 0 0.5 ] 1 0 (1)\n"
  "2: [0 0.5 1 1 ] x [0 0 0 0.5 ] 0.75 0 (1)\n"
  "3: [0 0 0.5 1 ] x [0 0 0 0.5 ] 0.25 0 (1)\n"
  "4: [0 0 0 0.5 ] x [0.5 1 1 1 ] 0 1 (1)\n"
  "5: [0.5 1 1 1 ] x [0.5 1 1 1 ] 1 1 (1)\n"
  "6: [0 0.5 1 1 ] x [0.5 1 1 1 ] 0.75 1 (1)\n"
  "7: [0 0 0.5 1 ] x [0.5 1 1 1 ] 0.25 1 (1)\n"
  "8: [0 0 0 0.5 ] x [0 0.5 1 1 ] 0 0.75 (1)\n"
  "9: [0.5 1 1 1 ] x [0 0.5 1 1 ] 1 0.75 (1)\n"
  "10: [0 0.5 1 1 ] x [0 0.5 1 1 ] 0.75 0.75 (1)\n"
  "11: [0 0 0.5 1 ] x [0 0.5 1 1 ] 0.25 0.75 (1)\n"
  "12: [0 0 0 0.5 ] x [0 0 0.5 1 ] 0 0.25 (1)\n"
  "13: [0.5 1 1 1 ] x [0 0 0.5 1 ] 1 0.25 (1)\n"
  "14: [0 0.5 1 1 ] x [0 0 0.5 1 ] 0.75 0.25 (1)\n"
  "15: [0 0 0.5 1 ] x [0 0 0.5 1 ] 0.25 0.25 (1)\n"
  "# Mesh lines:\n"
  "0 x [0, 1] (3)\n"
  "0.5 x [0, 1] (1)\n"
  "1 x [0, 1] (3)\n"
  "[0, 1] x 0 (3)\n"
  "[0, 1] x 0.5 (1)\n"
  "[0, 1] x 1 (3)\n"
  "# Elements:\n"
  "0 [2] : (0, 0) x (0.5, 0.5)    {0, 2, 3, 8, 10, 11, 12, 14, 15}\n"
  "1 [2] : (0.5, 0) x (1, 0.5)    {1, 2, 3, 9, 10, 11, 13, 14, 15}\n"
  "2 [2] : (0, 0.5) x (0.5, 1)    {4, 6, 7, 8, 10, 11, 12, 14, 15}\n"
  "3 [2] : (0.5, 0.5) x (1, 1)    {5, 6, 7, 9, 10, 11, 13, 14, 15}\n";

const char* squareFRTH_1 =
  "# LRSPLINE SURFACE\n"
  "#\tp1\tp2\tNbasis\tNline\tNel\tdim\trat\n"
  "\t3\t3\t9\t4\t1\t2\t0\n"
  "# Basis functions:\n"
  "0: [0 0 0 1 ] x [0 0 0 1 ] 0 0 (1)\n"
  "1: [0 0 1 1 ] x [0 0 0 1 ] 0.5 0 (1)\n"
  "2: [0 1 1 1 ] x [0 0 0 1 ] 1 0 (1)\n"
  "3: [0 0 0 1 ] x [0 0 1 1 ] 0 0.5 (1)\n"
  "4: [0 0 1 1 ] x [0 0 1 1 ] 0.5 0.5 (1)\n"
  "5: [0 1 1 1 ] x [0 0 1 1 ] 1 0.5 (1)\n"
  "6: [0 0 0 1 ] x [0 1 1 1 ] 0 1 (1)\n"
  "7: [0 0 1 1 ] x [0 1 1 1 ] 0.5 1 (1)\n"
  "8: [0 1 1 1 ] x [0 1 1 1 ] 1 1 (1)\n"
  "# Mesh lines:\n0 x [0, 1] (3)\n"
  "1 x [0, 1] (3)\n"
  "[0, 1] x 0 (3)\n"
  "[0, 1] x 1 (3)\n"
  "# Elements:\n"
  "0 [2] : (0, 0) x (1, 1)    {0, 1, 2, 3, 4, 5, 6, 7, 8}\n";

const char* squareRT_1 =
  "# LRSPLINE SURFACE\n"
  "#\tp1\tp2\tNbasis\tNline\tNel\tdim\trat\n"
  "\t3\t2\t6\t4\t1\t2\t0\n"
  "# Basis functions:\n"
  "0: [0 0 0 1 ] x [0 0 1 ] 0 0 (1)\n"
  "1: [0 0 1 1 ] x [0 0 1 ] 0.5 0 (1)\n"
  "2: [0 1 1 1 ] x [0 0 1 ] 1 0 (1)\n"
  "3: [0 0 0 1 ] x [0 1 1 ] 0 1 (1)\n"
  "4: [0 0 1 1 ] x [0 1 1 ] 0.5 1 (1)\n"
  "5: [0 1 1 1 ] x [0 1 1 ] 1 1 (1)\n"
  "# Mesh lines:\n"
  "0 x [0, 1] (3)\n"
  "1 x [0, 1] (3)\n"
  "[0, 1] x 0 (2)\n"
  "[0, 1] x 1 (2)\n"
  "# Elements:\n"
  "0 [2] : (0, 0) x (1, 1)    {0, 1, 2, 3, 4, 5}\n";

const char* squareRT_2 =
  "# LRSPLINE SURFACE\n"
  "#\tp1\tp2\tNbasis\tNline\tNel\tdim\trat\n"
  "\t2\t3\t6\t4\t1\t2\t0\n"
  "# Basis functions:\n"
  "0: [0 0 1 ] x [0 0 0 1 ] 0 0 (1)\n"
  "1: [0 1 1 ] x [0 0 0 1 ] 1 0 (1)\n"
  "2: [0 0 1 ] x [0 0 1 1 ] 0 0.5 (1)\n"
  "3: [0 1 1 ] x [0 0 1 1 ] 1 0.5 (1)\n"
  "4: [0 0 1 ] x [0 1 1 1 ] 0 1 (1)\n"
  "5: [0 1 1 ] x [0 1 1 1 ] 1 1 (1)\n"
  "# Mesh lines:\n0 x [0, 1] (2)\n"
  "1 x [0, 1] (2)\n"
  "[0, 1] x 0 (3)\n"
  "[0, 1] x 1 (3)\n"
  "# Elements:\n"
  "0 [2] : (0, 0) x (1, 1)    {0, 1, 2, 3, 4, 5}\n";

//! \brief An integrand for the thread groups of a projection, which uses none.
class NoIntegrand : public IntegrandBase
{
public:
  NoIntegrand() : IntegrandBase(2) {}
};

}


TEST_CASE("TestASMu2Dmx.WriteFRTH")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::FULL_CONT_RAISE_BASIS1,
    ASMmxBase::FULL_CONT_RAISE_BASIS2
  );

  const int basis = param == ASMmxBase::FULL_CONT_RAISE_BASIS1 ? 1 : 2;
  SECTION(basis == 1 ? "Raise basis 1" : "Raise basis 2") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxuSquare pch1({1,1});
    REQUIRE(pch1.generateFEMTopology());

    std::stringstream str;
    REQUIRE(pch1.write(str, 1));
    REQUIRE(str.str() == (basis == 1 ? squareFRTH_1 : ASMuSquare::square));

    str.str("");
    REQUIRE(pch1.write(str, 2));
    REQUIRE(str.str() == (basis == 2 ? squareFRTH_1 : ASMuSquare::square));

    REQUIRE(!pch1.write(str, 3));

    str.str("");
    REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
    REQUIRE(str.str() == ASMuSquare::square);

    str.str("");
    REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
    REQUIRE(str.str() == squareFRTH_1);

    REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));

    str.str("");
    REQUIRE(pch1.write(str, ASM::REFINEMENT_BASIS));
    REQUIRE(str.str() == squareFRTH_1);

    str.str("");
    REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
    REQUIRE(str.str() == ASMuSquare::square);
  }
}


TEST_CASE("TestASMu2Dmx.WriteRT")
{
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();
  ASMmxuSquare pch1({1,1,1});
  pch1.raiseOrder(1,1);
  REQUIRE(pch1.generateFEMTopology());

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == squareRT_1);

  str.str("");
  REQUIRE(pch1.write(str, 2));
  REQUIRE(str.str() == squareRT_2);

  str.str("");
  REQUIRE(pch1.write(str, 3));
  REQUIRE(str.str() == ASMuSquare::square);

  REQUIRE(!pch1.write(str, 4));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));

  str.str("");
  REQUIRE(pch1.write(str, ASM::REFINEMENT_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == ASMuSquare::square);
}


TEST_CASE("TestASMu2Dmx.WriteNedelec")
{
  // The curl-compatible components are the div-compatible ones swapped
  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  ASMbase::resetNumbering();
  ASMmxuSquare pch1({1,1,1});
  pch1.raiseOrder(1,1);
  REQUIRE(pch1.generateFEMTopology());

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == squareRT_2);

  str.str("");
  REQUIRE(pch1.write(str, 2));
  REQUIRE(str.str() == squareRT_1);

  str.str("");
  REQUIRE(pch1.write(str, 3));
  REQUIRE(str.str() == ASMuSquare::square);

  REQUIRE(!pch1.write(str, 4));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == squareFRTH_1);
}


TEST_CASE("TestASMu2Dmx.WriteSG")
{
  ASMmxBase::Type = ASMmxBase::SUBGRID;
  ASMbase::resetNumbering();
  ASMmxuSquare pch1({1,1});
  REQUIRE(pch1.generateFEMTopology());

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == squareTH_p);

  str.str("");
  REQUIRE(pch1.write(str, 2));
  REQUIRE(str.str() == ASMuSquare::square);

  REQUIRE(!pch1.write(str, 3));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == ASMuSquare::square);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == squareTH_p);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS_2));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::REFINEMENT_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == squareTH_p);
}


TEST_CASE("TestASMu2Dmx.WriteTH")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::REDUCED_CONT_RAISE_BASIS1,
    ASMmxBase::REDUCED_CONT_RAISE_BASIS2
  );

  const int basis = param == ASMmxBase::REDUCED_CONT_RAISE_BASIS1 ? 1 : 2;
  SECTION(basis == 1 ? "Raise basis 1" : "Raise basis 2") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxuSquare pch1({1,1});
    REQUIRE(pch1.uniformRefine(0, 1));
    REQUIRE(pch1.uniformRefine(1, 1));
    REQUIRE(pch1.generateFEMTopology());

    std::stringstream str;
    REQUIRE(pch1.write(str, 1));
    REQUIRE(str.str() ==  (basis == 1 ? squareTH_1 : squareTH_2));

    str.str("");
    REQUIRE(pch1.write(str, 2));
    REQUIRE(str.str() == (basis == 2 ? squareTH_1 : squareTH_2));

    REQUIRE(!pch1.write(str, 3));

    str.str("");
    REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
    REQUIRE(str.str() == squareTH_2);

    str.str("");
    REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
    REQUIRE(str.str() == squareTH_p);

    REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));

    str.str("");
    REQUIRE(pch1.write(str, ASM::REFINEMENT_BASIS));
    REQUIRE(str.str() == squareTH_p);

    str.str("");
    REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
    REQUIRE(str.str() == squareTH_2);
  }
}


TEST_CASE("TestASMu2Dmx.AddInterfaceElms")
{
  ASM2DmxTests<ASMmxuSquare>::AddInterfaceElms();
}


TEST_CASE("TestASMu2Dmx.SolutionTransfer")
{
  ASMumxTests<ASMmxuSquare>::SolutionTransfer();
}


TEST_CASE("TestASMu2Dmx.Evaluate")
{
  // A linear function is in both bases of the Taylor-Hood pair, so its
  // projection onto either reproduces it
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMmxuSquare pch({2,1});
  REQUIRE(pch.uniformRefine(0, 1));
  REQUIRE(pch.uniformRefine(1, 1));
  REQUIRE(pch.generateFEMTopology());

  const EvalFunction f("1.0+2.0*x+3.0*y");
  const int basis = GENERATE(1,2);
  CAPTURE(basis);

  RealArray vec;
  REQUIRE(pch.evaluate(&f, vec, basis, 0.0));
  REQUIRE(vec.size() == pch.getNoNodes(basis));

  // On the unit square the control points of the bases are their Greville
  // points, where the coefficients of a linear function are its values
  for (const LR::Basisfunction* b : pch.getBasis(basis)->getAllBasisfunctions())
  {
    const Vec3 X(b->cp(0), b->cp(1));
    REQUIRE_THAT(vec[b->getId()], WithinAbs(f(X), 1.0e-12));
  }

  // The projection leaves the numbering of the patches generated after it
  ASMmxuSquare next({2,1});
  REQUIRE(next.generateFEMTopology());
  REQUIRE(next.getNodeID(1) == static_cast<int>(pch.getNoNodes(0)) + 1);
  REQUIRE(next.getElmID(1) == static_cast<int>(pch.getNoElms()) + 1);
}


TEST_CASE("TestASMu2Dmx.EvaluateQuadrature")
{
  // A quartic function is projected with the quadrature of the mixed patch,
  // as a single-basis patch on the same basis with the same quadrature does
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMmxuSquare pch({2,1});
  REQUIRE(pch.uniformRefine(0, 1));
  REQUIRE(pch.uniformRefine(1, 1));
  REQUIRE(pch.generateFEMTopology());
  pch.setGauss(4);

  const EvalFunction f("x*x*x*x+y*y*y*y");
  const int basis = GENERATE(1,2);
  CAPTURE(basis);

  RealArray vec;
  REQUIRE(pch.evaluate(&f, vec, basis, 0.0));

  std::stringstream str;
  str << *pch.getBasis(basis);
  ASMu2D ref(2,1);
  REQUIRE(ref.read(str));
  REQUIRE(ref.generateFEMTopology());
  ref.setGauss(4);
  static_cast<ASMbase&>(ref).generateThreadGroups(NoIntegrand(),true,false);

  RealArray refVec;
  REQUIRE(ref.evaluate(&f, refVec, 1, 0.0));
  REQUIRE(vec.size() == refVec.size());
  for (size_t i = 0; i < vec.size(); ++i)
    REQUIRE_THAT(vec[i], WithinAbs(refVec[i], 1.0e-12));
}


TEST_CASE("TestASMu2Dmx.EvaluateRational")
{
  // A quarter of an annulus, which is rational in the angular direction
  const char* annulus =
    "200 1 0 0\n2 1\n"
    "2 2\n0 0 1 1\n"
    "3 3\n0 0 0 1 1 1\n"
    "1 0 1\n2 0 1\n"
    "0.7071067811865476 0.7071067811865476 0.7071067811865476\n"
    "1.4142135623730951 1.4142135623730951 0.7071067811865476\n"
    "0 1 1\n0 2 1\n";

  // The radius is linear in the radial parameter, and thereby in both bases
  // of the Taylor-Hood pair where these are rational as the geometry is
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMu2Dmx pch(2,{2,1});
  std::stringstream geo(annulus);
  REQUIRE(pch.read(geo));
  REQUIRE(pch.uniformRefine(1, 1));
  REQUIRE(pch.generateFEMTopology());

  const EvalFunction f("sqrt(x*x+y*y)");
  const int basis = GENERATE(1,2);
  CAPTURE(basis);

  RealArray vec;
  REQUIRE(pch.evaluate(&f, vec, basis, 0.0));
  REQUIRE(vec.size() == pch.getNoNodes(basis));

  // The radius is one plus the radial parameter, whose coefficients are
  // the Greville points
  for (const LR::Basisfunction* b : pch.getBasis(basis)->getAllBasisfunctions())
    REQUIRE_THAT(vec[b->getId()],
                 WithinAbs(1.0 + b->getGrevilleParameter()[0], 1.0e-12));
}
