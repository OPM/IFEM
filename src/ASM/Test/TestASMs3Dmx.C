//==============================================================================
//!
//! \file TestASMs3Dmx.C
//!
//! \date Aug 25 2023
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for structured 3D mixed spline FE models.
//!
//==============================================================================

#include "ASMCube.h"
#include "MixedJumpIntegrand.h"

#include "GoTools/trivariate/SplineVolume.h"

#include "Catch2Support.h"


namespace {

const char* cubeTH_1 =
  "700 1 0 0\n"
  "3 0\n"
  "5 3\n"
  "0 0 0 0.5 0.5 1 1 1\n"
  "5 3\n"
  "0 0 0 0.5 0.5 1 1 1\n"
  "5 3\n"
  "0 0 0 0.5 0.5 1 1 1\n"
  "0 0 0\n"
  "0.25 0 0\n"
  "0.5 0 0\n"
  "0.75 0 0\n"
  "1 0 0\n"
  "0 0.25 0\n"
  "0.25 0.25 0\n"
  "0.5 0.25 0\n"
  "0.75 0.25 0\n"
  "1 0.25 0\n"
  "0 0.5 0\n"
  "0.25 0.5 0\n"
  "0.5 0.5 0\n"
  "0.75 0.5 0\n"
  "1 0.5 0\n"
  "0 0.75 0\n"
  "0.25 0.75 0\n"
  "0.5 0.75 0\n"
  "0.75 0.75 0\n"
  "1 0.75 0\n"
  "0 1 0\n"
  "0.25 1 0\n"
  "0.5 1 0\n"
  "0.75 1 0\n"
  "1 1 0\n"
  "0 0 0.25\n"
  "0.25 0 0.25\n"
  "0.5 0 0.25\n"
  "0.75 0 0.25\n"
  "1 0 0.25\n"
  "0 0.25 0.25\n"
  "0.25 0.25 0.25\n"
  "0.5 0.25 0.25\n"
  "0.75 0.25 0.25\n"
  "1 0.25 0.25\n"
  "0 0.5 0.25\n"
  "0.25 0.5 0.25\n"
  "0.5 0.5 0.25\n"
  "0.75 0.5 0.25\n"
  "1 0.5 0.25\n"
  "0 0.75 0.25\n"
  "0.25 0.75 0.25\n"
  "0.5 0.75 0.25\n"
  "0.75 0.75 0.25\n"
  "1 0.75 0.25\n"
  "0 1 0.25\n"
  "0.25 1 0.25\n"
  "0.5 1 0.25\n"
  "0.75 1 0.25\n"
  "1 1 0.25\n"
  "0 0 0.5\n"
  "0.25 0 0.5\n"
  "0.5 0 0.5\n"
  "0.75 0 0.5\n"
  "1 0 0.5\n"
  "0 0.25 0.5\n"
  "0.25 0.25 0.5\n"
  "0.5 0.25 0.5\n"
  "0.75 0.25 0.5\n"
  "1 0.25 0.5\n"
  "0 0.5 0.5\n"
  "0.25 0.5 0.5\n"
  "0.5 0.5 0.5\n"
  "0.75 0.5 0.5\n"
  "1 0.5 0.5\n"
  "0 0.75 0.5\n"
  "0.25 0.75 0.5\n"
  "0.5 0.75 0.5\n"
  "0.75 0.75 0.5\n"
  "1 0.75 0.5\n"
  "0 1 0.5\n"
  "0.25 1 0.5\n"
  "0.5 1 0.5\n"
  "0.75 1 0.5\n"
  "1 1 0.5\n"
  "0 0 0.75\n"
  "0.25 0 0.75\n"
  "0.5 0 0.75\n"
  "0.75 0 0.75\n"
  "1 0 0.75\n"
  "0 0.25 0.75\n"
  "0.25 0.25 0.75\n"
  "0.5 0.25 0.75\n"
  "0.75 0.25 0.75\n"
  "1 0.25 0.75\n"
  "0 0.5 0.75\n"
  "0.25 0.5 0.75\n"
  "0.5 0.5 0.75\n"
  "0.75 0.5 0.75\n"
  "1 0.5 0.75\n"
  "0 0.75 0.75\n"
  "0.25 0.75 0.75\n"
  "0.5 0.75 0.75\n"
  "0.75 0.75 0.75\n"
  "1 0.75 0.75\n"
  "0 1 0.75\n"
  "0.25 1 0.75\n"
  "0.5 1 0.75\n"
  "0.75 1 0.75\n"
  "1 1 0.75\n"
  "0 0 1\n"
  "0.25 0 1\n"
  "0.5 0 1\n"
  "0.75 0 1\n"
  "1 0 1\n"
  "0 0.25 1\n"
  "0.25 0.25 1\n"
  "0.5 0.25 1\n"
  "0.75 0.25 1\n"
  "1 0.25 1\n"
  "0 0.5 1\n"
  "0.25 0.5 1\n"
  "0.5 0.5 1\n"
  "0.75 0.5 1\n"
  "1 0.5 1\n"
  "0 0.75 1\n"
  "0.25 0.75 1\n"
  "0.5 0.75 1\n"
  "0.75 0.75 1\n"
  "1 0.75 1\n"
  "0 1 1\n"
  "0.25 1 1\n"
  "0.5 1 1\n"
  "0.75 1 1\n"
  "1 1 1\n\n";

const char* cubeTH_p =
  "700 1 0 0\n"
  "3 0\n"
  "4 3\n"
  "0 0 0 0.5 1 1 1\n"
  "4 3\n"
  "0 0 0 0.5 1 1 1\n"
  "4 3\n"
  "0 0 0 0.5 1 1 1\n"
  "0 0 0\n"
  "0.25 0 0\n"
  "0.75 0 0\n"
  "1 0 0\n"
  "0 0.25 0\n"
  "0.25 0.25 0\n"
  "0.75 0.25 0\n"
  "1 0.25 0\n"
  "0 0.75 0\n"
  "0.25 0.75 0\n"
  "0.75 0.75 0\n"
  "1 0.75 0\n"
  "0 1 0\n"
  "0.25 1 0\n"
  "0.75 1 0\n"
  "1 1 0\n"
  "0 0 0.25\n"
  "0.25 0 0.25\n"
  "0.75 0 0.25\n"
  "1 0 0.25\n"
  "0 0.25 0.25\n"
  "0.25 0.25 0.25\n"
  "0.75 0.25 0.25\n"
  "1 0.25 0.25\n"
  "0 0.75 0.25\n"
  "0.25 0.75 0.25\n"
  "0.75 0.75 0.25\n"
  "1 0.75 0.25\n"
  "0 1 0.25\n"
  "0.25 1 0.25\n"
  "0.75 1 0.25\n"
  "1 1 0.25\n"
  "0 0 0.75\n"
  "0.25 0 0.75\n"
  "0.75 0 0.75\n"
  "1 0 0.75\n"
  "0 0.25 0.75\n"
  "0.25 0.25 0.75\n"
  "0.75 0.25 0.75\n"
  "1 0.25 0.75\n"
  "0 0.75 0.75\n"
  "0.25 0.75 0.75\n"
  "0.75 0.75 0.75\n"
  "1 0.75 0.75\n"
  "0 1 0.75\n"
  "0.25 1 0.75\n"
  "0.75 1 0.75\n"
  "1 1 0.75\n"
  "0 0 1\n"
  "0.25 0 1\n"
  "0.75 0 1\n"
  "1 0 1\n"
  "0 0.25 1\n"
  "0.25 0.25 1\n"
  "0.75 0.25 1\n"
  "1 0.25 1\n"
  "0 0.75 1\n"
  "0.25 0.75 1\n"
  "0.75 0.75 1\n"
  "1 0.75 1\n"
  "0 1 1\n"
  "0.25 1 1\n"
  "0.75 1 1\n"
  "1 1 1\n\n";

const char* cubeTH_2 =
  "700 1 0 0\n"
  "3 0\n"
  "3 2\n"
  "0 0 0.5 1 1\n"
  "3 2\n"
  "0 0 0.5 1 1\n"
  "3 2\n"
  "0 0 0.5 1 1\n"
  "0 0 0\n"
  "0.5 0 0\n"
  "1 0 0\n"
  "0 0.5 0\n"
  "0.5 0.5 0\n"
  "1 0.5 0\n"
  "0 1 0\n"
  "0.5 1 0\n"
  "1 1 0\n"
  "0 0 0.5\n"
  "0.5 0 0.5\n"
  "1 0 0.5\n"
  "0 0.5 0.5\n"
  "0.5 0.5 0.5\n"
  "1 0.5 0.5\n"
  "0 1 0.5\n"
  "0.5 1 0.5\n"
  "1 1 0.5\n"
  "0 0 1\n"
  "0.5 0 1\n"
  "1 0 1\n"
  "0 0.5 1\n"
  "0.5 0.5 1\n"
  "1 0.5 1\n"
  "0 1 1\n"
  "0.5 1 1\n"
  "1 1 1\n\n";

const char* cubeFRTH_1 =
  "700 1 0 0\n"
  "3 0\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "0 0 0\n"
  "0.5 0 0\n"
  "1 0 0\n"
  "0 0.5 0\n"
  "0.5 0.5 0\n"
  "1 0.5 0\n"
  "0 1 0\n"
  "0.5 1 0\n"
  "1 1 0\n"
  "0 0 0.5\n"
  "0.5 0 0.5\n"
  "1 0 0.5\n"
  "0 0.5 0.5\n"
  "0.5 0.5 0.5\n"
  "1 0.5 0.5\n"
  "0 1 0.5\n"
  "0.5 1 0.5\n"
  "1 1 0.5\n"
  "0 0 1\n"
  "0.5 0 1\n"
  "1 0 1\n"
  "0 0.5 1\n"
  "0.5 0.5 1\n"
  "1 0.5 1\n"
  "0 1 1\n"
  "0.5 1 1\n"
  "1 1 1\n\n";

const char* cubeRT_1 =
  "700 1 0 0\n"
  "3 0\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "2 2\n"
  "0 0 1 1\n"
  "2 2\n"
  "0 0 1 1\n"
  "0 0 0\n"
  "0.5 0 0\n"
  "1 0 0\n"
  "0 1 0\n"
  "0.5 1 0\n"
  "1 1 0\n"
  "0 0 1\n"
  "0.5 0 1\n"
  "1 0 1\n"
  "0 1 1\n"
  "0.5 1 1\n"
  "1 1 1\n\n";

const char* cubeRT_2 =
  "700 1 0 0\n"
  "3 0\n"
  "2 2\n"
  "0 0 1 1\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "2 2\n"
  "0 0 1 1\n"
  "0 0 0\n"
  "1 0 0\n"
  "0 0.5 0\n"
  "1 0.5 0\n"
  "0 1 0\n"
  "1 1 0\n"
  "0 0 1\n"
  "1 0 1\n"
  "0 0.5 1\n"
  "1 0.5 1\n"
  "0 1 1\n"
  "1 1 1\n\n";

const char* cubeRT_3 =
  "700 1 0 0\n"
  "3 0\n"
  "2 2\n"
  "0 0 1 1\n"
  "2 2\n"
  "0 0 1 1\n"
  "3 3\n"
  "0 0 0 1 1 1\n"
  "0 0 0\n"
  "1 0 0\n"
  "0 1 0\n"
  "1 1 0\n"
  "0 0 0.5\n"
  "1 0 0.5\n"
  "0 1 0.5\n"
  "1 1 0.5\n"
  "0 0 1\n"
  "1 0 1\n"
  "0 1 1\n"
  "1 1 1\n\n";

}


TEST_CASE("TestASMs3Dmx.WriteFRTH")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::FULL_CONT_RAISE_BASIS1,
    ASMmxBase::FULL_CONT_RAISE_BASIS2
  );
  const int basis = param == ASMmxBase::FULL_CONT_RAISE_BASIS1 ? 1 : 2;
  SECTION(basis == 1 ? "Raise basis 1" : "Raise basis 2") {
    ASMmxBase::Type = param;

    ASMbase::resetNumbering();
    ASMmxCube pch1({1,1});
    REQUIRE(pch1.generateFEMTopology());

    std::stringstream str;
    REQUIRE(pch1.write(str, 1));
    REQUIRE(str.str() == (basis == 1 ? cubeFRTH_1 : ASMCube::cube));

    str.str("");
    REQUIRE(pch1.write(str, 2));
    REQUIRE(str.str() ==  (basis == 2 ? cubeFRTH_1 : ASMCube::cube));

    REQUIRE(!pch1.write(str, 3));

    str.str("");
    REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
    REQUIRE(str.str() == ASMCube::cube);

    str.str("");
    REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
    REQUIRE(str.str() == cubeFRTH_1);

    REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));
    REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

    str.str("");
    REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
    REQUIRE(str.str() == ASMCube::cube);
  }
}


TEST_CASE("TestASMs3Dmx.WriteRT")
{
  ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
  ASMbase::resetNumbering();
  ASMmxCube pch1({1,1,1});
  pch1.raiseOrder(1,1,1);
  REQUIRE(pch1.generateFEMTopology());

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == cubeRT_1);

  str.str("");
  REQUIRE(pch1.write(str, 2));
  REQUIRE(str.str() == cubeRT_2);

  str.str("");
  REQUIRE(pch1.write(str, 3));
  REQUIRE(str.str() == cubeRT_3);

  str.str("");
  REQUIRE(pch1.write(str, 4));
  REQUIRE(str.str() == ASMCube::cube);

  REQUIRE(!pch1.write(str, 5));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == cubeFRTH_1);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == cubeFRTH_1);

  REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));
  REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == ASMCube::cube);
}


TEST_CASE("TestASMs3Dmx.Nedelec")
{
  ASMmxBase::Type = ASMmxBase::CURL_COMPATIBLE;
  ASMbase::resetNumbering();
  ASMmxCube pch1({1,1,1,0});
  pch1.raiseOrder(1,1,1);
  REQUIRE(pch1.generateFEMTopology());

  // Component b is one order lower in direction b,
  // and the last basis is one order lower in all directions
  const int b = GENERATE(1, 2, 3, 4);
  for (int d = 0; d < 3; ++d)
    REQUIRE(pch1.getBasis(b)->order(d) == (b == 4 || b == d+1 ? 2 : 3));

  // The geometry basis is left as it is
  for (int d = 0; d < 3; ++d)
    REQUIRE(pch1.getBasis(ASM::GEOMETRY_BASIS)->order(d) == 3);

  std::stringstream str;
  REQUIRE(pch1.write(str, 4));
  REQUIRE(str.str() == ASMCube::cube);
}


TEST_CASE("TestASMs3Dmx.WriteSG")
{
  ASMmxBase::Type = ASMmxBase::SUBGRID;
  ASMbase::resetNumbering();
  ASMmxCube pch1({1,1});
  REQUIRE(pch1.generateFEMTopology());

  std::stringstream str;
  REQUIRE(pch1.write(str, 1));
  REQUIRE(str.str() == cubeTH_p);

  str.str("");
  REQUIRE(pch1.write(str, 2));
  REQUIRE(str.str() == ASMCube::cube);

  REQUIRE(!pch1.write(str, 3));

  str.str("");
  REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
  REQUIRE(str.str() == ASMCube::cube);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
  REQUIRE(str.str() == cubeTH_p);

  str.str("");
  REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS_2));
  REQUIRE(str.str() == cubeFRTH_1);

  REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

  str.str("");
  REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
  REQUIRE(str.str() == cubeTH_p);
}


TEST_CASE("TestASMs3Dmx.WriteTH")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::REDUCED_CONT_RAISE_BASIS1,
    ASMmxBase::REDUCED_CONT_RAISE_BASIS2
  );
  const int basis = param == ASMmxBase::REDUCED_CONT_RAISE_BASIS1 ? 1 : 2;
  SECTION(basis == 1 ? "Raise basis 1" : "Raise basis 2") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxCube pch1({1,1});
    REQUIRE(pch1.uniformRefine(0, 1));
    REQUIRE(pch1.uniformRefine(1, 1));
    REQUIRE(pch1.uniformRefine(2, 1));
    REQUIRE(pch1.generateFEMTopology());

    std::stringstream str;
    REQUIRE(pch1.write(str, 1));
    REQUIRE(str.str() == (basis == 1 ? cubeTH_1 : cubeTH_2));

    str.str("");
    REQUIRE(pch1.write(str, 2));
    REQUIRE(str.str() == (basis == 2 ? cubeTH_1 : cubeTH_2));

    REQUIRE(!pch1.write(str, 3));

    str.str("");
    REQUIRE(pch1.write(str, ASM::GEOMETRY_BASIS));
    REQUIRE(str.str() == cubeTH_2);

    str.str("");
    REQUIRE(pch1.write(str, ASM::PROJECTION_BASIS));
    REQUIRE(str.str() == cubeTH_p);

    REQUIRE(!pch1.write(str, ASM::PROJECTION_BASIS_2));
    REQUIRE(!pch1.write(str, ASM::REFINEMENT_BASIS));

    str.str("");
    REQUIRE(pch1.write(str, ASM::INTEGRATION_BASIS));
    REQUIRE(str.str() == cubeTH_2);
  }
}


TEST_CASE("TestASMs3Dmx.ContinuousBasis")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::DIV_COMPATIBLE,
    ASMmxBase::CURL_COMPATIBLE
  );

  SECTION(param == ASMmxBase::DIV_COMPATIBLE ? "Div" : "Curl") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxCube pch1({1,1,1});
    pch1.raiseOrder(1,1,1);
    REQUIRE(pch1.generateFEMTopology());

    // The last basis of either pair is what the derivative of its vector
    // space lands in, taken patch by patch, so it is tied to nothing
    REQUIRE(pch1.isContinuousBasis(1));
    REQUIRE(pch1.isContinuousBasis(2));
    REQUIRE(pch1.isContinuousBasis(3));
    REQUIRE(!pch1.isContinuousBasis(4));

    // And either pair holds its vector DOFs as coefficients of a reference
    // basis, which change sign with the parameter they belong to
    pch1.setPiolaMapped(true);
    REQUIRE(pch1.dofsFollowParametrization(1));
    REQUIRE(pch1.dofsFollowParametrization(2));
    REQUIRE(pch1.dofsFollowParametrization(3));
    REQUIRE(!pch1.dofsFollowParametrization(4));
  }
}


TEST_CASE("TestASMs3Dmx.ContinuousOverBoundary")
{
  const ASMmxBase::MixedType param = GENERATE(
    ASMmxBase::DIV_COMPATIBLE,
    ASMmxBase::CURL_COMPATIBLE
  );

  const bool div = param == ASMmxBase::DIV_COMPATIBLE;
  SECTION(div ? "Div" : "Curl") {
    ASMmxBase::Type = param;
    ASMbase::resetNumbering();
    ASMmxCube pch1({1,1,1});
    pch1.raiseOrder(1,1,1);
    REQUIRE(pch1.generateFEMTopology());

    // Faces 1 and 2 hold u constant and the component through them is on
    // the first basis, 3 and 4 hold v, 5 and 6 hold w. An H(div) field
    // carries the component through a face over it and an H(curl) field
    // the two along it, so the two pairs answer the one way and the other
    for (int face = 1; face <= 6; face++)
    {
      const size_t through = (face+1)/2;
      for (size_t b = 1; b <= 3; b++)
        REQUIRE(pch1.isContinuousOverBoundary(face,b) ==
                (div ? b == through : b != through));

      // Neither carries the last basis over anything
      REQUIRE(!pch1.isContinuousOverBoundary(face,4));
    }
  }

  // A pair continuous in everything it has is continuous over every face
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMbase::resetNumbering();
  ASMmxCube pch2({1,1});
  REQUIRE(pch2.generateFEMTopology());

  for (int face = 1; face <= 6; face++)
    for (size_t b = 1; b <= 2; b++)
      REQUIRE(pch2.isContinuousOverBoundary(face,b));
}


TEST_CASE("TestASMs3Dmx.InterfacePoints")
{
  // Both sides of an interface have their own global element number, age
  // and local coordinates, on a patch numbered after another one
  const ASMmxBase::MixedType oldType = ASMmxBase::Type;
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;

  ASMbase::resetNumbering();
  ASMmxCube first({1,1});
  REQUIRE(first.uniformRefine(0,3));
  REQUIRE(first.uniformRefine(1,2));
  REQUIRE(first.uniformRefine(2,1));
  REQUIRE(first.generateFEMTopology());

  ASMmxCube pch({1,1});
  REQUIRE(pch.uniformRefine(0,2));
  REQUIRE(pch.uniformRefine(1,1));
  REQUIRE(pch.uniformRefine(2,1));
  REQUIRE(pch.generateFEMTopology());
  pch.setGauss(2);

  // The patch has 3x2x2 elements
  checkInterfacePoints(pch,ASMs3D::InterfaceChecker(pch),
                       [](int iel, double* ub)
                       {
                         const int i = (iel-1)%3;
                         const int j = (iel-1)/3%2;
                         const int k = (iel-1)/6;
                         ub[0] = i/3.0; ub[1] = (i+1)/3.0;
                         ub[2] = j/2.0; ub[3] = (j+1)/2.0;
                         ub[4] = k/2.0; ub[5] = (k+1)/2.0;
                       },1.5);

  ASMmxBase::Type = oldType;
}


TEST_CASE("TestASMs3Dmx.InterfaceJumps")
{
  // A field on a C1 first basis has no jumps in its normal derivative on a
  // C1 non-affine geometry, when the derivatives of the neighbor element
  // are mapped with its own coordinates
  const ASMmxBase::MixedType oldType = ASMmxBase::Type;
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;

  std::istringstream is("700 1 0 0\n3 0\n"
                        "3 3\n0 0 0 1 1 1\n3 3\n0 0 0 1 1 1\n"
                        "3 3\n0 0 0 1 1 1\n"
                        "0 0 0\n0.5 0.1 0\n1 0 0.1\n"
                        "0.1 0.5 0\n0.6 0.6 0.1\n1.1 0.4 0\n"
                        "0 1 0\n0.4 1.1 0\n1 1 0.1\n"
                        "0 0 0.5\n0.5 0 0.6\n1 0.1 0.5\n"
                        "0 0.5 0.4\n0.5 0.5 0.5\n1 0.6 0.5\n"
                        "0.1 1 0.5\n0.5 1 0.6\n1 1 0.5\n"
                        "0 0 1\n0.5 0 1.1\n1 0 1\n"
                        "0 0.5 1\n0.4 0.5 1\n1 0.5 1.1\n"
                        "0 1 1\n0.5 1.1 1\n1 1 1\n");
  ASMs3Dmx pch({3,1});
  REQUIRE(pch.read(is));
  REQUIRE(pch.uniformRefine(0,1));
  REQUIRE(pch.uniformRefine(1,1));
  REQUIRE(pch.uniformRefine(2,1));
  ASMbase::resetNumbering();
  REQUIRE(pch.generateFEMTopology());
  pch.setGauss(3);

  checkNoJumps(pch,ASMs3D::InterfaceChecker(pch));

  ASMmxBase::Type = oldType;
}
