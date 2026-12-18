//==============================================================================
//!
//! \file TestASMs2Dmx.C
//!
//! \date Aug 25 2023
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for structured 2D mixed spline FE models.
//!
//==============================================================================

#include "ASMmxBase.h"
#include "ASMSquare.h"
#include "FiniteElement.h"
#include "LocalIntegral.h"
#include "MixedJumpIntegrand.h"
#include "TimeDomain.h"
#include "Vec3Oper.h"

#include "ASM2DmxTests.h"

#include "Catch2Support.h"

#include <numeric>


namespace {

// formatting matches write routine, do not change
const char* squareTH_1 =
  "200 1 0 0\n"
  "2 0\n"
  "5 3\n"
  "0 0 0 0.5 0.5 1 1 1\n"
  "5 3\n"
  "0 0 0 0.5 0.5 1 1 1\n"
  "0 0\n"
  "0.25 0\n"
  "0.5 0\n"
  "0.75 0\n"
  "1 0\n"
  "0 0.25\n"
  "0.25 0.25\n"
  "0.5 0.25\n"
  "0.75 0.25\n"
  "1 0.25\n"
  "0 0.5\n"
  "0.25 0.5\n"
  "0.5 0.5\n"
  "0.75 0.5\n"
  "1 0.5\n"
  "0 0.75\n"
  "0.25 0.75\n"
  "0.5 0.75\n"
  "0.75 0.75\n"
  "1 0.75\n"
  "0 1\n"
  "0.25 1\n"
  "0.5 1\n"
  "0.75 1\n"
  "1 1\n\n";

// formatting matches write routine, do not change
const char* squareTH_2 =
  "200 1 0 0\n"
  "2 0\n"
  "3 2\n"
  "0 0 0.5 1 1\n"
  "3 2\n"
  "0 0 0.5 1 1\n"
  "0 0\n"
  "0.5 0\n"
  "1 0\n"
  "0 0.5\n"
  "0.5 0.5\n"
  "1 0.5\n"
  "0 1\n"
  "0.5 1\n"
  "1 1\n\n";

const char* squareTH_p =
  "200 1 0 0\n"
  "2 0\n"
  "4 3\n"
  "0 0 0 0.5 1 1 1\n"
  "4 3\n"
  "0 0 0 0.5 1 1 1\n"
  "0 0\n"
  "0.25 0\n"
  "0.75 0\n"
  "1 0\n"
  "0 0.25\n"
  "0.25 0.25\n"
  "0.75 0.25\n"
  "1 0.25\n"
  "0 0.75\n"
  "0.25 0.75\n"
  "0.75 0.75\n"
  "1 0.75\n"
  "0 1\n"
  "0.25 1\n"
  "0.75 1\n"
  "1 1\n\n";

const char* squareFRTH_1 =
  "200 1 0 0\n"
  "2 0\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "0 0\n"
  "0.5 0\n"
  "1 0\n"
  "0 0.5\n"
  "0.5 0.5\n"
  "1 0.5\n"
  "0 1\n"
  "0.5 1\n"
  "1 1\n\n";

const char* squareRT_1 =
  "200 1 0 0\n"
  "2 0\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "2 2\n"
  "0 0 1 1\n"
  "0 0\n"
  "0.5 0\n"
  "1 0\n"
  "0 1\n"
  "0.5 1\n"
  "1 1\n\n";

const char* squareRT_2 =
  "200 1 0 0\n"
  "2 0\n"
  "2 2\n"
  "0 0 1 1\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "0 0\n"
  "1 0\n"
  "0 0.5\n"
  "1 0.5\n"
  "0 1\n"
  "1 1\n\n";

}


TEST_CASE("TestASMs2Dmx.WriteFRTH")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::FULL_CONT_RAISE_BASIS1,
    ASMmxBase::FULL_CONT_RAISE_BASIS2
  );

  const int basis = param == ASMmxBase::FULL_CONT_RAISE_BASIS1 ? 1 : 2;
  SECTION(basis == 1 ? "Raise basis 1" : "Raise basis 2") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxSquare pch1({1,1});
    REQUIRE(pch1.generateFEMTopology());

    std::stringstream str;
    REQUIRE(pch1.write(str, 1));
    REQUIRE(str.str() == (basis == 1 ? squareFRTH_1 : ASMSquare::square));

    str.str("");
    REQUIRE(pch1.write(str, 2));
    REQUIRE(str.str() == (basis == 2 ? squareFRTH_1 : ASMSquare::square));

    REQUIRE(!pch1.write(str, 3));

    str.str("");
    REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
    REQUIRE(str.str() == ASMSquare::square);

    str.str("");
    REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
    REQUIRE(str.str() == squareFRTH_1);

    REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));
    REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

    str.str("");
    REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
    REQUIRE(str.str() == ASMSquare::square);
  }
}


TEST_CASE("TestASMs2Dmx.WriteRT")
{
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();
  ASMmxSquare pch1({1,1,1});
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
  REQUIRE(str.str() == ASMSquare::square);

  REQUIRE(!pch1.write(str, 4));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));
  REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == ASMSquare::square);
}


TEST_CASE("TestASMs2Dmx.WriteNedelec")
{
  // The curl-compatible components are the div-compatible ones swapped
  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  ASMbase::resetNumbering();
  ASMmxSquare pch1({1,1,1});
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
  REQUIRE(str.str() == ASMSquare::square);

  REQUIRE(!pch1.write(str, 4));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == squareFRTH_1);
}


TEST_CASE("TestASMs2Dmx.WriteSG")
{
  ASMmxBase::Type = ASMmxBase::SUBGRID;
  ASMbase::resetNumbering();
  ASMmxSquare pch1({1,1});
  REQUIRE(pch1.generateFEMTopology());

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == squareTH_p);

  str.str("");
  REQUIRE(pch1.write(str, 2));
  REQUIRE(str.str() == ASMSquare::square);

  REQUIRE(!pch1.write(str, 3));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == ASMSquare::square);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == squareTH_p);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS_2));
  REQUIRE(str.str() == squareFRTH_1);

  REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == squareTH_p);
}


TEST_CASE("TestASMs2Dmx.WriteTH")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::REDUCED_CONT_RAISE_BASIS1,
    ASMmxBase::REDUCED_CONT_RAISE_BASIS2
  );

  const int basis = param == ASMmxBase::REDUCED_CONT_RAISE_BASIS1 ? 1 : 2;
  SECTION(basis == 1 ? "Raise basis 1" : "Raise basis 2") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxSquare pch1({1,1});
    REQUIRE(pch1.uniformRefine(0, 1));
    REQUIRE(pch1.uniformRefine(1, 1));
    REQUIRE(pch1.generateFEMTopology());

    std::stringstream str;
    REQUIRE(pch1.write(str, 1));
    REQUIRE(str.str() == (basis == 1 ? squareTH_1 : squareTH_2));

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
    REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

    str.str("");
    REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
    REQUIRE(str.str() == squareTH_2);
  }
}


TEST_CASE("TestASMs2Dmx.ContinuousBasis")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::DIV_COMPATIBLE,
    ASMmxBase::CURL_COMPATIBLE
  );

  SECTION(param == ASMmxBase::DIV_COMPATIBLE ? "Div" : "Curl") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxSquare pch1({1,1,1});
    pch1.raiseOrder(1,1);
    REQUIRE(pch1.generateFEMTopology());

    // The last basis of either pair is what the derivative of its vector
    // space lands in, taken patch by patch, so it is tied to nothing
    REQUIRE(pch1.isContinuousBasis(1));
    REQUIRE(pch1.isContinuousBasis(2));
    REQUIRE(!pch1.isContinuousBasis(3));

    // And either pair holds its vector DOFs as coefficients of a reference
    // basis, which change sign with the parameter they belong to
    pch1.setPiolaMapped(true);
    REQUIRE(pch1.dofsFollowParametrization(1));
    REQUIRE(pch1.dofsFollowParametrization(2));
    REQUIRE(!pch1.dofsFollowParametrization(3));
  }

  // A pair which is continuous in everything it has keeps every basis
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMmxSquare pch2({1,1});
  REQUIRE(pch2.generateFEMTopology());

  pch2.setPiolaMapped(true);
  for (size_t b = 1; b <= 2; b++)
  {
    REQUIRE(pch2.isContinuousBasis(b));
    REQUIRE(!pch2.dofsFollowParametrization(b));
  }
}


TEST_CASE("TestASMs2Dmx.ContinuousOverBoundary")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::DIV_COMPATIBLE,
    ASMmxBase::CURL_COMPATIBLE
  );

  const bool div = param == ASMmxBase::DIV_COMPATIBLE;
  SECTION(div ? "Div" : "Curl") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxSquare pch1({1,1,1});
    pch1.raiseOrder(1,1);
    REQUIRE(pch1.generateFEMTopology());

    // Edges 1 and 2 hold u constant and the component through them is on
    // the first basis, edges 3 and 4 hold v and theirs is the second. An
    // H(div) field carries the component through an edge over it and an
    // H(curl) field the one along it, so the two pairs answer the one way
    // and the other
    for (int edge = 1; edge <= 4; edge++)
    {
      const size_t through = (edge+1)/2;
      for (size_t b = 1; b <= 2; b++)
        REQUIRE(pch1.isContinuousOverBoundary(edge,b) ==
                (div ? b == through : b != through));

      // Neither carries the last basis over anything
      REQUIRE(!pch1.isContinuousOverBoundary(edge,3));
    }
  }

  // A pair continuous in everything it has is continuous over every edge
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMmxSquare pch2({1,1});
  REQUIRE(pch2.generateFEMTopology());

  for (int edge = 1; edge <= 4; edge++)
    for (size_t b = 1; b <= 2; b++)
      REQUIRE(pch2.isContinuousOverBoundary(edge,b));
}


TEST_CASE("TestASMs2Dmx.AddInterfaceElms")
{
  ASM2DmxTests<ASMmxSquare>::AddInterfaceElms();
}


TEST_CASE("TestASMs2Dmx.InterfaceJumps")
{
  // A field on a C1 first basis has no jumps in its normal derivative on a
  // C1 non-affine geometry, when the derivatives of the neighbor element
  // are mapped with its own coordinates
  const ASMmxBase::MixedType oldType = ASMmxBase::Type;
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;

  std::istringstream is("200 1 0 0\n2 0\n"
                        "3 3\n0 0 0 1 1 1\n3 3\n0 0 0 1 1 1\n"
                        "0 0\n0.5 0.1\n1 0\n"
                        "0.1 0.5\n0.6 0.6\n1.1 0.4\n"
                        "0 1\n0.4 1.1\n1 1\n");
  ASMs2Dmx pch(2,{2,1});
  REQUIRE(pch.read(is));
  REQUIRE(pch.uniformRefine(0,2));
  REQUIRE(pch.uniformRefine(1,1));
  ASMbase::resetNumbering();
  REQUIRE(pch.generateFEMTopology());
  pch.setGauss(3);

  checkNoJumps(pch,ASMs2D::InterfaceChecker(pch));

  ASMmxBase::Type = oldType;
}


namespace {

//! \brief Restores the mixed type when going out of scope.
struct MixedTypeScope
{
  //! \brief The constructor sets the mixed type to use.
  explicit MixedTypeScope(ASMmxBase::MixedType type) : old(ASMmxBase::Type)
  { ASMmxBase::Type = type; }
  //! \brief The destructor restores the previous mixed type.
  ~MixedTypeScope() { ASMmxBase::Type = old; }
  ASMmxBase::MixedType old; //!< The mixed type to restore
};


//! \brief Element data for the lower-order basis check.
class ElmNodes : public LocalIntegral
{
public:
  IntVec nodes;              //!< Nodes of the element
  std::vector<size_t> sizes; //!< Element size of each basis
};


//! \brief Integrand checking the solution basis against the geometry mapping.
//! \details The solution basis interpolates an affine geometry exactly,
//! so its nodal coordinates reproduce the point and the identity gradient.
class LowerOrderChecker : public IntegrandBase
{
public:
  explicit LowerOrderChecker(const ASMbase& p) : IntegrandBase(2), pch(p) {}

  using IntegrandBase::getLocalIntegral;
  LocalIntegral* getLocalIntegral(size_t, size_t, bool) const override
  {
    return new ElmNodes();
  }

  using IntegrandBase::initElement;
  bool initElement(const IntVec& MNPC, const std::vector<size_t>& elem_sizes,
                   const std::vector<size_t>&, LocalIntegral& elmInt) override
  {
    static_cast<ElmNodes&>(elmInt).nodes = MNPC;
    static_cast<ElmNodes&>(elmInt).sizes = elem_sizes;
    return true;
  }

  using IntegrandBase::evalIntMx;
  bool evalIntMx(LocalIntegral& elmInt, const MxFiniteElement& fe,
                 const Vec3& X) const override
  {
    const ElmNodes& elm = static_cast<const ElmNodes&>(elmInt);
    if (elm.sizes.size() != 1 || elm.nodes.size() != elm.sizes.front() ||
        fe.basis(1).size() != elm.sizes.front())
      return false;

    Vec3 Xh;
    Matrix dXh(2,2);
    for (size_t i = 0; i < elm.nodes.size(); i++) {
      const Vec3 Xi = pch.getCoord(elm.nodes[i]+1);
      Xh += fe.basis(1)(i+1)*Xi;
      for (unsigned short int d = 1; d <= 2; d++)
        for (unsigned short int k = 1; k <= 2; k++)
          dXh(d,k) += Xi[d-1]*fe.grad(1)(i+1,k);
    }

    for (unsigned short int d = 1; d <= 2; d++) {
      if (std::abs(Xh[d-1] - X[d-1]) > 1.0e-12)
        return false;
      for (unsigned short int k = 1; k <= 2; k++)
        if (std::abs(dXh(d,k) - (d == k ? 1.0 : 0.0)) > 1.0e-12)
          return false;
    }

#pragma omp atomic
    area += fe.detJxW;
    return true;
  }

  mutable double area = 0.0; //!< Integrated area of the patch

private:
  const ASMbase& pch; //!< The patch being integrated
};


//! \brief Global integral that allows integrating the elements in any order.
class AnyOrderIntegral : public GlobalIntegral
{
public:
  bool threadSafe() const override { return true; }
};

}


TEST_CASE("TestASMs2Dmx.WriteLowerOrder")
{
  MixedTypeScope scope(ASMmxBase::LOWER_ORDER);
  ASMbase::resetNumbering();
  ASMmxSquare pch1({1});
  pch1.raiseOrder(1,1);
  REQUIRE(pch1.generateFEMTopology());
  REQUIRE(pch1.getNoBasis() == 1);
  REQUIRE(pch1.getNoNodes(1) == 4);

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == ASMSquare::square);

  REQUIRE(!pch1.write(str, 2));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == squareFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == ASMSquare::square);

  // A linear geometry has no lower-order basis to offer
  ASMmxSquare pch2({1});
  REQUIRE(!pch2.generateFEMTopology());
}


TEST_CASE("TestASMs2Dmx.IntegrateLowerOrder")
{
  // A quadratic geometry of the rectangle [0,2]x[0,1]
  const char* rectangle =
    "200 1 0 0\n"
    "2 0\n"
    "3 3\n"
    "0 0 0 1 1 1\n"
    "3 3\n"
    "0 0 0 1 1 1\n"
    "0 0\n"
    "1 0\n"
    "2 0\n"
    "0 0.5\n"
    "1 0.5\n"
    "2 0.5\n"
    "0 1\n"
    "1 1\n"
    "2 1\n";

  MixedTypeScope scope(ASMmxBase::LOWER_ORDER);
  ASMbase::resetNumbering();
  ASMs2Dmx pch(2,{1});
  std::stringstream geo(rectangle);
  REQUIRE(pch.read(geo));
  REQUIRE(pch.uniformRefine(0,1));
  REQUIRE(pch.uniformRefine(1,2));
  REQUIRE(pch.generateFEMTopology());
  REQUIRE(pch.getNoElms() == 6);
  REQUIRE(pch.getNoNodes(1) == 12);

  LowerOrderChecker itg(pch);
  AnyOrderIntegral dummy;
  pch.setGauss(2);
  REQUIRE(pch.integrate(itg,dummy,TimeDomain()));
  REQUIRE_THAT(itg.area, WithinRel(2.0));
}
