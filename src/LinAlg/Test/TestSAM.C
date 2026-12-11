//==============================================================================
//!
//! \file TestSAM.C
//!
//! \date Mar 29 2016
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Unit tests for SAM
//!
//==============================================================================

#include "SAM.h"
#include "SIM2D.h"
#include "ASMbase.h"
#include "ASMmxBase.h"

#include "Catch2Support.h"

#include <fstream>
#include <numeric>


namespace
{
  using CharVec = std::vector<unsigned char>;

  void check_intmatrices_equal (const SAM* sam, const std::string& path)
  {
    std::vector<IntSet> A;
    sam->getDofCouplings(A);

    std::ifstream ifs(path);
    for (size_t i = 0; i < A.size(); i++)
    {
      size_t nv;
      ifs >> nv;
      REQUIRE(nv >= A[i].size());

      IntVec B(nv);
      for (int& b : B)
        ifs >> b;
      size_t j = 0;
      for (int a : A[i])
        CHECK(a == B[j++]);
    }
  };

  class MySIM : public SIM2D
  {
  public:
    template<class T> MySIM (const char* infile, const T& nf) : SIM2D(nf)
    {
      REQUIRE(this->read(infile));
      REQUIRE(this->preprocess());
    }
  };
}


TEST_CASE("TestSAM.SingleBasis1P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_1P.xinp",1);

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_singlebasis_1P.ref");

  for (int i = 1; i <= sam->getNoNodes(); ++i)
    CHECK(sam->getEquation(i, 1) == i);
}


TEST_CASE("TestSAM.SingleBasisDirichlet1P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_dir_1P.xinp",1);

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_singlebasis_dir_1P.ref");

  int i, eq = 1;
  for (i = 1; i <= 3; ++i) {
    CHECK(sam->getEquation(3*(i-1)+1, 1) == eq++);
    CHECK(sam->getEquation(3*(i-1)+2, 1) == eq++);
    CHECK(sam->getEquation(3*(i-1)+3, 1) == 0);
  }
}


TEST_CASE("TestSAM.MixedBasis1P")
{
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;
  ASMmxBase::itgBasis = 2;

  MySIM sim("src/LinAlg/Test/refdata/sam_2D_1P.xinp",CharVec{1,1});

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_mixedbasis_1P.ref");

  for (int i = 1; i <= sam->getNoNodes(); ++i)
    CHECK(sam->getEquation(i, 1) == i);
}


TEST_CASE("TestSAM.MixedBasisDirichlet1P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_dir_1P.xinp",CharVec{1,1});

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_mixedbasis_dir_1P.ref");

  int i, eq = 1;
  for (i = 1; i <= 4; ++i) {
    CHECK(sam->getEquation(4*(i-1)+1, 1) == eq++);
    CHECK(sam->getEquation(4*(i-1)+2, 1) == eq++);
    CHECK(sam->getEquation(4*(i-1)+3, 1) == eq++);
    CHECK(sam->getEquation(4*(i-1)+4, 1) == 0);
  }

  for (i = 17; i <= 25; ++i)
    CHECK(sam->getEquation(i, 1) == eq++);
}


TEST_CASE("TestSAM.SingleBasis2P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_2P.xinp",1);

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_singlebasis_2P.ref");

  for (int i = 1; i <= sam->getNoNodes(); ++i)
    CHECK(sam->getEquation(i, 1) == i);
}


TEST_CASE("TestSAM.MixedBasis2P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_2P.xinp",CharVec{1,1});

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_mixedbasis_2P.ref");

  for (int i = 1; i <= sam->getNoNodes(); ++i)
    CHECK(sam->getEquation(i, 1) == i);
}


TEST_CASE("TestSAM.SingleBasisDirichlet2P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_dir_2P.xinp",1);

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_singlebasis_dir_2P.ref");

  CHECK(sam->getEquation(1, 1) == 1);
  CHECK(sam->getEquation(2, 1) == 2);
  CHECK(sam->getEquation(3, 1) == 3);
  CHECK(sam->getEquation(4, 1) == 4);
  CHECK(sam->getEquation(5, 1) == 0);
  CHECK(sam->getEquation(6, 1) == 0);
}


TEST_CASE("TestSAM.MixedBasisDirichlet2P")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_dir_2P.xinp",CharVec{1,1});

  const SAM* sam = sim.getSAM();
  check_intmatrices_equal(sam, "src/LinAlg/Test/refdata/sam_2D_mixedbasis_dir_2P.ref");

  int i, eq = 1;
  for (i = 1; i <= 13; ++i)
    CHECK(sam->getEquation(i, 1) == eq++);

  const ASMbase* pch = sim.getPatch(2);
  for (i = 1; i <= 3; ++i) {
    CHECK(sam->getEquation(pch->getNodeID((i-1)*3+2), 1) == eq++);
    CHECK(sam->getEquation(pch->getNodeID((i-1)*3+3), 1) == 0);
  }
  CHECK(sam->getEquation(20, 1) == eq++);
  CHECK(sam->getEquation(21, 1) == eq++);
}


TEST_CASE("TestSAM.NodeAndLocalDof")
{
  for (unsigned char nf : {1, 2})
  {
    MySIM sim("src/LinAlg/Test/refdata/sam_2D_dir_1P.xinp",nf);

    const SAM* sam = sim.getSAM();
    int nEq = 0;
    for (int inod = 1; inod <= sam->getNoNodes(); inod++)
      for (int ldof = 1; ldof <= nf; ldof++)
        if (int ieq = sam->getEquation(inod,ldof); ieq > 0)
        {
          ++nEq;
          CHECK(sam->getNodeAndLocalDof(ieq,true) == std::make_pair(inod,ldof));
        }

    CHECK(nEq == sam->getNoEquations());
  }
}


TEST_CASE("TestSAM.Norms")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_1P.xinp",3);

  const SAM* sam = sim.getSAM();

  const size_t neq = sam->getNoEquations();
  const size_t nno = sam->getNoNodes();
  REQUIRE(neq == 3*nno);

  Vector x(neq),y(neq);
  std::iota(x.begin(),x.end(),1.0);

  size_t comp = 1;
  double refn = neq-2;
  double norm = sam->normInf(x,comp);
  CHECK(norm == refn);
  CHECK(comp == nno);

  comp = 2;
  refn = neq-1;
  norm = sam->normInf(x,comp);
  CHECK(norm == refn);
  CHECK(comp == nno);

  comp = 3;
  refn = neq;
  norm = sam->normInf(x,comp);
  CHECK(norm == refn);
  CHECK(comp == nno);

  comp = 999;
  refn = neq*neq + (neq-1)*(neq-1) + (neq-2)*(neq-2);
  norm = sam->normInf(x,comp);
  CHECK(norm*norm == refn);
  CHECK(comp == nno);

  comp = 2;
  norm = sam->normInf(y,comp);
  CHECK(norm == 0.0);
  CHECK(comp == 1);

  comp = 999;
  norm = sam->normInf(y,comp);
  CHECK(norm == 0.0);
  CHECK(comp == 1);
}


TEST_CASE("TestSAM.ApplyDirichletPeriodic")
{
  // Periodic in x, with the edge y = 0 fixed.
  // With mixed bases the periodicity is imposed by constraint equations.
  const char* geometry = "<geometry>"
    "<refine patch='1' u='3' v='3'/>"
    "<periodic patch='1' dir='1'/>"
    "<topologysets><set name='bottom' type='edge'>"
    "<item patch='1'>3</item></set></topologysets>"
    "</geometry>";
  const char* bcs = "<boundaryconditions>"
    "<dirichlet set='bottom' comp='1'/></boundaryconditions>";

  SIM2D sim({1,1});
  REQUIRE(sim.loadXML(geometry));
  REQUIRE(sim.loadXML(bcs));
  REQUIRE(sim.preprocess());
  const SAM* sam = sim.getSAM();
  REQUIRE(sam->getNoConstraints() > 0);

  // Distinct values in all nodes
  const int nnod = sim.getNoNodes();
  REQUIRE(sam->getNoDOFs() == nnod);
  Vector v(nnod);
  std::iota(v.begin(),v.end(),1.0);
  REQUIRE(sam->applyDirichlet(v));

  // The fixed nodes of the first basis are zero, and the nodes at x = 1
  // equal those at x = 0 of the same basis, also in the corner of the fixed
  // edge, the master of which is fixed
  const int nb1 = sim.getPatch(1)->getNoNodes(1);
  auto&& basis = [nb1](int i) { return i <= nb1 ? 1 : 2; };
  int nslave = 0;
  for (int i = 1; i <= nnod; i++) {
    const Vec4 X = sim.getNodeCoord(i);
    if (X.y == 0.0 && basis(i) == 1)
      REQUIRE(v(i) == 0.0);
    if (X.x == 1.0)
      for (int j = 1; j <= nnod; j++)
        if (const Vec4 Y = sim.getNodeCoord(j);
            basis(j) == basis(i) && Y.x == 0.0 && Y.y == X.y) {
          REQUIRE(v(i) == v(j));
          ++nslave;
        }
  }
  // All nodes at x = 1 are constrained, except the fixed corner
  REQUIRE(nslave == sam->getNoConstraints() + 1);
}


TEST_CASE("TestSAM.Constraint")
{
  // Periodic in x, such that the nodes on one side are those on the other
  const char* geometry = "<geometry>"
    "<refine patch='1' u='3' v='3'/>"
    "<periodic patch='1' dir='1'/>"
    "</geometry>";

  SIM2D sim({1,1});
  REQUIRE(sim.loadXML(geometry));
  REQUIRE(sim.preprocess());
  const SAM* sam = sim.getSAM();
  REQUIRE(sam->getNoConstraints() > 0);

  IntVec meq;
  RealArray coef;
  int nconstr = 0;
  const int* meqn = sam->getMEQN();
  const int nnod = sim.getNoNodes();
  for (int inod = 1; inod <= nnod; inod++)
    if (int ieq = meqn[inod-1]; ieq < 0)
    {
      // The constraint is the node on the opposite side with the same y,
      // with nothing added
      REQUIRE(sam->getConstraint(-ieq,meq,coef) == 0.0);
      REQUIRE(meq.size() == 1);
      REQUIRE(coef == RealArray{1.0});
      const Vec4 X = sim.getNodeCoord(inod);
      int master = 0;
      for (int jnod = 1; jnod <= nnod && !master; jnod++)
        if (meqn[jnod-1] == meq.front())
          master = jnod;
      REQUIRE(master > 0);
      const Vec4 Y = sim.getNodeCoord(master);
      REQUIRE(X.x + Y.x == 1.0);
      REQUIRE(X.x*Y.x == 0.0);
      REQUIRE(Y.y == X.y);
      ++nconstr;
    }
  REQUIRE(nconstr == sam->getNoConstraints());

  // Out of range
  REQUIRE(sam->getConstraint(0,meq,coef) == 0.0);
  REQUIRE(meq.empty());
  REQUIRE(sam->getConstraint(nconstr+1,meq,coef) == 0.0);
  REQUIRE(coef.empty());
}


TEST_CASE("TestSAM.ScaleDOFs")
{
  MySIM sim("src/LinAlg/Test/refdata/sam_2D_1P.xinp",CharVec{1,1});

  const SAM* sam = sim.getSAM();
  Vector v(sam->getNoDOFs());
  std::iota(v.begin(),v.end(),1.0);
  Vector u(v);
  sam->scaleVec(u,100.0,'D');

  const int nnodD = sam->getNoNodes('D');
  for (size_t i = 0; i < u.size(); i++)
    if (static_cast<int>(i) < nnodD)
      CHECK(u[i] == v[i]*100.0);
    else
      CHECK(u[i] == v[i]);
}
