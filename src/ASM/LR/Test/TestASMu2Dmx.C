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
#include "Test/MixedJumpIntegrand.h"

#include <LRSpline/Element.h>
#include <LRSpline/LRSplineSurface.h>

#include "Catch2Support.h"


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


/*!
  \brief Integrates the squared jump of the normal flux of a Piola mapped
  field, constant in the reference coordinates, over the element interfaces.
*/

class FluxJumpIntegrand : public MixedJumpIntegrand
{
public:
  //! \brief The constructor sets the number of spatial dimensions.
  FluxJumpIntegrand() : MixedJumpIntegrand(2) {}

  //! \brief Returns the integrand type.
  int getIntegrandType() const override
  {
    return INTERFACE_TERMS | CONTRAVARIANT;
  }

  using MixedJumpIntegrand::evalBouMx;
  //! \brief Evaluates the jump of the normal flux at an interface point.
  bool evalBouMx(LocalIntegral& elmInt, const MxFiniteElement& fe1,
                 const MxFiniteElement& fe2,
                 const Vec3&, const Vec3& normal) const override
  {
    // The field is one in the first reference direction on both sides
    double jump = 0.0;
    for (const MxFiniteElement* fe : { &fe1, &fe2 })
    {
      Vector c(fe->P_contra.N.cols());
      for (size_t i = 1; i <= fe->basis(1).size(); i++)
        c(i) = 1.0;
      const Vector v = fe->P_contra.N * c;
      for (size_t k = 1; k <= v.size(); k++)
        jump += (fe == &fe1 ? 1.0 : -1.0) * v(k)*normal[k-1];
    }

    static_cast<ElmMats&>(elmInt).b[0](1) += jump*jump*fe1.detJxW;
    return true;
  }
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


TEST_CASE("TestASMu2Dmx.InterfaceChecker")
{
  // After local refinement, the elements of the first basis are ordered
  // differently than those of the geometry. The interface checker gives the
  // element boundaries with neighbors of the elements of the first basis,
  // which the interface integrals of the mixed patches loop over.
  const ASMmxBase::MixedType oldType = ASMmxBase::Type;
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMmxuSquare pch({2,1});
  REQUIRE(pch.uniformRefine(0,1));
  REQUIRE(pch.uniformRefine(1,2));
  REQUIRE(pch.generateFEMTopology());

  IntSet functions;
  pch.getFunctionsForElements(functions,{0,5},false);
  LR::RefineData prm(true);
  prm.options = { 10, 1, 2 };
  prm.elements.assign(functions.begin(),functions.end());
  Vectors sol;
  REQUIRE(pch.refine(prm,sol));
  ASMbase::resetNumbering();
  REQUIRE(pch.generateFEMTopology());

  const LR::LRSplineSurface* basis = pch.getBasis(1);
  bool reordered = false;
  for (const LR::Element* el : basis->getAllElements())
  {
    const LR::Element* gel = pch.getBasis(ASM::GEOMETRY_BASIS)->getElement(el->getId());
    reordered |= gel->umin() != el->umin() || gel->vmin() != el->vmin();
  }
  REQUIRE(reordered);

  ASMu2D::InterfaceChecker iChk(pch);
  for (const LR::Element* el : basis->getAllElements())
  {
    INFO("element " << el->getId()+1);
    short int status = 0;
    if (el->umin() > 0.0) status |= 1;
    if (el->umax() < 1.0) status |= 2;
    if (el->vmin() > 0.0) status |= 4;
    if (el->vmax() < 1.0) status |= 8;
    CHECK(iChk.hasContribution(el->getId()+1) == status);
  }

  ASMmxBase::Type = oldType;
}


TEST_CASE("TestASMu2Dmx.InterfaceFlux")
{
  // A div-compatible pair carries the normal flux of a field unbroken over
  // the element edges, also on a geometry which is not affine, when both
  // sides are evaluated at the same point
  const ASMmxBase::MixedType oldType = ASMmxBase::Type;
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;

  // The geometry X = (u, (1+u)*v)
  std::istringstream is("200 1 0 0\n2 0\n"
                        "2 2\n0 0 1 1\n2 2\n0 0 1 1\n"
                        "0 0\n1 0\n0 1\n1 2\n");
  ASMbase::resetNumbering();
  ASMu2Dmx pch(2,{1,1,1});
  REQUIRE(pch.read(is));
  REQUIRE(pch.raiseOrder(1,1));
  REQUIRE(pch.uniformRefine(0,1));
  REQUIRE(pch.uniformRefine(1,1));
  REQUIRE(pch.generateFEMTopology());
  pch.setGauss(3);

  FluxJumpIntegrand itg;
  ElementValues jumps;
  REQUIRE(pch.integrate(itg,jumps,TimeDomain(),ASMu2D::InterfaceChecker(pch)));
  REQUIRE(jumps.values.size() == pch.getNoElms());
  for (const std::pair<const int,double>& elm : jumps.values)
  {
    INFO("element " << elm.first);
    REQUIRE(elm.second < 1e-24);
  }

  ASMmxBase::Type = oldType;
}


TEST_CASE("TestASMu2Dmx.InterfacePoints")
{
  // Both sides of an interface have their own global element number and
  // local coordinates, also where an element has several neighbors along
  // an edge, on a patch numbered after another one
  const ASMmxBase::MixedType oldType = ASMmxBase::Type;
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;

  ASMbase::resetNumbering();
  ASMmxuSquare first({1,1});
  REQUIRE(first.uniformRefine(0,3));
  REQUIRE(first.uniformRefine(1,3));
  REQUIRE(first.generateFEMTopology());

  ASMmxuSquare pch({1,1});
  REQUIRE(pch.uniformRefine(0,1));
  REQUIRE(pch.uniformRefine(1,2));
  REQUIRE(pch.generateFEMTopology());

  IntSet functions;
  pch.getFunctionsForElements(functions,{0,5},false);
  LR::RefineData prm(true);
  prm.options = { 10, 1, 2 };
  prm.elements.assign(functions.begin(),functions.end());
  Vectors sol;
  REQUIRE(pch.refine(prm,sol));
  REQUIRE(pch.generateFEMTopology());
  pch.setGauss(2);

  const LR::LRSplineSurface* itg = pch.getBasis(ASM::INTEGRATION_BASIS);
  REQUIRE(pch.getNoElms() > 6);
  checkInterfacePoints(pch,ASMu2D::InterfaceChecker(pch),
                       [itg](int iel, double* ub)
                       {
                         const LR::Element* el = itg->getElement(iel-1);
                         ub[0] = el->umin(); ub[1] = el->umax();
                         ub[2] = el->vmin(); ub[3] = el->vmax();
                       },-1.0);

  ASMmxBase::Type = oldType;
}
