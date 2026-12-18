//==============================================================================
//!
//! \file TestSIM.C
//!
//! \date Apr 27 2016
//!
//! \author Arne Morten Kvarving / NTNU
//!
//! \brief Tests for various expected SIM behavior.
//!
//==============================================================================

#include "SAM.h"
#include "SIM1D.h"
#include "SIM2D.h"
#include "SIM3D.h"
#include "ASM2D.h"
#include "ASM3D.h"
#include "ASMbase.h"
#include "ASMmxBase.h"
#include "IntegrandBase.h"
#include "Vec3Oper.h"

#include "Catch2Support.h"

#include <array>
#include <cmath>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <string>


namespace {

// Sets the type of mixed spaces, and restores the old one on exit
class MixedTypeScope
{
public:
  explicit MixedTypeScope(ASMmxBase::MixedType type)
    : oldType(ASMmxBase::Type), oldItgBasis(ASMmxBase::itgBasis)
  {
    ASMmxBase::Type = type;
  }

  ~MixedTypeScope()
  {
    ASMmxBase::Type = oldType;
    ASMmxBase::itgBasis = oldItgBasis;
  }

private:
  ASMmxBase::MixedType oldType;
  char oldItgBasis;
};


// An integrand asking for the Piola mapping only
class PiolaIntegrand : public IntegrandBase
{
public:
  explicit PiolaIntegrand(int dim) : IntegrandBase(dim) {}

  int getIntegrandType() const override { return Integrand::PIOLA_MAPPING; }
};


// A simulator whose patches are Piola mapped
class PiolaSIM3D : public SIM3D
{
public:
  PiolaSIM3D() : SIM3D(std::vector<unsigned char>{1,1,1,1})
  {
    myProblem = new PiolaIntegrand(3);
  }
};


// The same in two dimensions
class PiolaSIM2D : public SIM2D
{
public:
  explicit PiolaSIM2D(bool check = false)
    : SIM2D(std::vector<unsigned char>{1,1,1},check)
  {
    myProblem = new PiolaIntegrand(2);
  }
};


// Whether any interface of the geometry joins an edge of one parameter to an
// edge of the other, which is what pairs a basis with another on the far side
bool hasTurnedEdge(const std::string& xml)
{
  for (size_t i = xml.find("<connection"); i != std::string::npos;
       i = xml.find("<connection",i+1))
  {
    const size_t end = xml.find('>',i);
    const std::string c = xml.substr(i,end-i);
    const size_t m = c.find("medge=\""), s = c.find("sedge=\"");
    if (m == std::string::npos || s == std::string::npos)
      continue;

    // Edges 1 and 2 hold the first parameter constant, 3 and 4 the second
    if ((c[m+7] <= '2') != (c[s+7] <= '2'))
      return true;
  }
  return false;
}

}


template<class Dim> class TestProjectSIM : public Dim
{
public:
  TestProjectSIM(const SIMinput::CharVec& nf) : Dim(nf)
  {
    Dim::myProblem = new TestProjectIntegrand(Dim::dimension);
    REQUIRE(this->createDefaultModel());
    REQUIRE(this->preprocess());
  }
  virtual ~TestProjectSIM() {}

  bool addMixedMADOF(unsigned char basis, unsigned char nndof)
  {
    return this->addMADOF(basis, nndof);
  }

private:
  class TestProjectIntegrand : public IntegrandBase
  {
  public:
    TestProjectIntegrand(int dim) : IntegrandBase(dim) {}

    using IntegrandBase::evalSol;
    virtual bool evalSol(Vector& s, const FiniteElement&, const Vec3& X,
                         const std::vector<int>&) const
    {
      s.resize(1);
      s(1) = X.sum();
      return true;
    }

    virtual size_t getNoFields(int) const { return 1; }
  };
};


TEST_CASE("TestSIM2D.UniqueBoundaryNodes")
{
  const char* boundary_nodes = "<geometry>"
    "<patchfile>src/ASM/Test/refdata/square-4-orient0.g2</patchfile>"
    "<topology>"
    "  <connection master='1' medge='4' slave='2' sedge='3'/>"
    "  <connection master='1' medge='2' slave='3' sedge='1'/>"
    "  <connection master='2' medge='2' slave='4' sedge='1'/>"
    "  <connection master='3' medge='4' slave='4' sedge='3'/>"
    "</topology>"
    "<topologysets>"
    "  <set name='dir' type='edge'>"
    "    <item patch='1'>3</item>"
    "    <item patch='3'>3</item>"
    "  </set>"
    "</topologysets>"
    "</geometry>";

  SIM2D sim(1);
  REQUIRE(sim.loadXML(boundary_nodes));
  REQUIRE(sim.createFEMmodel());

  std::vector<int> vec;
  sim.getBoundaryNodes(sim.getUniquePropertyCode("dir",0),vec);

  std::sort(vec.begin(), vec.end());
  REQUIRE(std::unique(vec.begin(), vec.end()) == vec.end());
}


TEST_CASE("TestSIM2D.ClosureValues")
{
  // Which end points a condition gives up is stated by the closure. What it
  // does with them is the constraint layer's business and is checked there;
  // what matters here is that the three ways of saying it are understood and
  // that anything else is refused rather than quietly taken for the whole.
  auto model = [](const char* closure)
  {
    std::string xml = "<geometry><refine patch='1' u='3' v='3'/>"
                      "<topologysets><set name='side' type='edge'";
    if (closure) xml += std::string(" closure='") + closure + "'";
    return xml + "><item patch='1'>1</item></set></topologysets></geometry>";
  };

  for (const char* closure : std::array<const char*,4>{nullptr,"open","start","end"})
  {
    INFO("closure " << (closure ? closure : "(none)"));
    SIM2D sim(1);
    REQUIRE(sim.loadXML(model(closure).c_str()));
    REQUIRE(sim.createFEMmodel());
  }

  SIM2D bad(1);
  REQUIRE_FALSE(bad.loadXML(model("sideways").c_str()));
}


TEST_CASE("TestSIM.ClosureOfAnItemWithoutEndsIsIgnored")
{
  // A closure gives up an end point of a boundary item. The whole of a
  // patch is bounded by items rather than by two points, so it has none,
  // and a closure written on one is read as the closed item it is.
  auto model = [](const char* type)
  {
    return std::string("<geometry><topologysets><set name='whole' type='") +
           type + "' closure='open'><item patch='1'>1</item></set>"
                  "</topologysets></geometry>";
  };

  auto&& closureOf = [](const SIMinput& sim)
  {
    const TopEntity& items = sim.getEntity("whole");
    REQUIRE(items.size() == 1);
    return std::make_pair(items.begin()->idim,items.begin()->closure);
  };

  SIM1D one(1);
  REQUIRE(one.loadXML(model("edge").c_str()));
  CHECK(closureOf(one) == std::make_pair<short int,short int>(1,ASM::CLOSED));

  SIM2D two(1);
  REQUIRE(two.loadXML(model("face").c_str()));
  CHECK(closureOf(two) == std::make_pair<short int,short int>(2,ASM::CLOSED));

  SIM3D three(1);
  REQUIRE(three.loadXML(model("volume").c_str()));
  CHECK(closureOf(three) == std::make_pair<short int,short int>(3,ASM::CLOSED));

  // The items which do have ends keep them, the whole of a boundary given
  // up being written as the negative dimension it has always been
  SIM2D edge(1);
  REQUIRE(edge.loadXML(model("edge").c_str()));
  CHECK(closureOf(edge) == std::make_pair<short int,short int>(-1,ASM::OPEN));
  SIM3D face(1);
  REQUIRE(face.loadXML(model("face").c_str()));
  CHECK(closureOf(face) ==
        std::make_pair<short int,short int>(-2,ASM::wholeBoundary(2)));
}


TEST_CASE("TestSIM3D.ClosureOfAFace")
{
  // A face is named a parameter direction at a time, in the order of its
  // own two, and one word covers both. A word which is not a closure at
  // all is refused rather than taken for part of what was meant.
  auto model = [](const char* closure)
  {
    return std::string("<geometry><topologysets>"
                       "<set name='side' type='face' closure='") + closure +
           "'><item patch='1'>1</item></set></topologysets></geometry>";
  };

  for (const char* closure : {"open", "closed end", "start end", "open open"})
  {
    INFO("closure " << closure);
    SIM3D sim(1);
    CHECK(sim.loadXML(model(closure).c_str()));
  }

  for (const char* closure : {"sideways", "start sideways"})
  {
    INFO("closure " << closure);
    SIM3D sim(1);
    CHECK_FALSE(sim.loadXML(model(closure).c_str()));
  }

  // A word more than the face has directions is ignored, the ones it does
  // have being named first
  auto&& closureOf = [&model](const char* closure)
  {
    SIM3D sim(1);
    REQUIRE(sim.loadXML(model(closure).c_str()));
    const TopEntity& items = sim.getEntity("side");
    REQUIRE(items.size() == 1);
    return items.begin()->closure;
  };

  CHECK(closureOf("open end start") == closureOf("open end"));
}


TEST_CASE("TestSIM.ClosureFromAnInputFile")
{
  // What an input file asks for has to reach the patch: a closure is read
  // from the topology set, carried on the property, and taken off the item
  // when the condition is resolved. Each direction of this model has five
  // nodes, so an edge of it has five and a face twenty-five, and what each
  // closure leaves is counted.
  struct Case
  {
    int dim;             //!< Number of parameter directions of the model
    const char* type;    //!< Which kind of item the condition is on
    const char* closure; //!< What it gives up, or none at all
    size_t fixed;        //!< How many nodes are left constrained
  };
  const Case param = GENERATE(
    Case{2, "edge", nullptr,      5},
    Case{2, "edge", "start",      4},
    Case{2, "edge", "end",        4},
    Case{2, "edge", "open",       3},
    Case{3, "edge", "start",      4},
    Case{3, "edge", "open",       3},
    Case{3, "face", nullptr,     25},
    Case{3, "face", "open",       9},
    Case{3, "face", "closed end", 20},
    Case{3, "face", "start end",  16},
    Case{3, "face", "end",        16}
  );

  SECTION(std::to_string(param.dim) + "D " + param.type + " " +
          (param.closure ? param.closure : "closed"))
  {
    const std::string file = "/tmp/ifem_closure_test.xinp";
    {
      std::ofstream os(file);
      os <<"<simulation><geometry>"
         <<"<refine patch='1' u='3' v='3' w='3'/>"
         <<"<topologysets><set name='side' type='"<< param.type <<"'";
      if (param.closure) os <<" closure='"<< param.closure <<"'";
      os <<"><item patch='1'>1</item></set></topologysets>"
         <<"</geometry><boundaryconditions>"
         <<"<dirichlet set='side' comp='1'/>"
         <<"</boundaryconditions></simulation>"<< std::endl;
    }

    std::unique_ptr<SIMbase> sim;
    if (param.dim == 2)
      sim = std::make_unique<SIM2D>(1);
    else
      sim = std::make_unique<SIM3D>(1);

    REQUIRE(sim->read(file.c_str()));
    REQUIRE(sim->preprocess());

    size_t fixed = 0;
    for (int n = 1; n <= sim->getSAM()->getNoNodes(); n++)
      if (sim->getSAM()->getEquation(n,1) == 0)
        ++fixed;

    CHECK(fixed == param.fixed);
  }
}


TEST_CASE("TestSIM.ItemNamedAgainWithTheOlderSpelling")
{
  // A negative dimension is the older way of saying an item gives up the
  // whole of its boundary, and carries no closure of its own. Naming the
  // item again has to reach that too, in either order.
  auto&& fixedNodes = [](const char* first, const char* second)
  {
    const std::string file = "/tmp/ifem_closure_dim.xinp";
    {
      std::ofstream os(file);
      os <<"<simulation><geometry>"
         <<"<refine patch='1' u='3' v='3'/><topologysets>"
         <<"<set name='side' "<< first <<"><item patch='1'>1</item></set>"
         <<"<set name='side' "<< second <<"><item patch='1'>1</item></set>"
         <<"</topologysets></geometry><boundaryconditions>"
         <<"<dirichlet set='side' comp='1'/>"
         <<"</boundaryconditions></simulation>"<< std::endl;
    }

    SIM2D sim(1);
    REQUIRE(sim.read(file.c_str()));
    REQUIRE(sim.preprocess());

    size_t fixed = 0;
    for (int n = 1; n <= sim.getSAM()->getNoNodes(); n++)
      if (sim.getSAM()->getEquation(n,1) == 0)
        ++fixed;
    return fixed;
  };

  const char* whole = "type='edge'";
  const char* older = "dimension='-1'";

  // Whichever of the two comes last is what the edge is
  CHECK(fixedNodes(older,whole) == 5);
  CHECK(fixedNodes(whole,older) == 3);

  // And a closure which names an end of it reaches past the older one too
  CHECK(fixedNodes(older,"type='edge' closure='start'") == 4);
}


TEST_CASE("TestSIM.ClosureOfAnItemNamedAgain")
{
  // A set which names an item it already holds says what that item is now,
  // closure and all. The items are ordered without their closure, so the
  // one already there has to make way for it.
  auto&& fixedNodes = [](const char* closure)
  {
    const std::string file = "/tmp/ifem_closure_again.xinp";
    {
      std::ofstream os(file);
      os <<"<simulation><geometry sets='true'>"
         <<"<refine patch='1' u='3' v='3'/>"
         <<"<topologysets><set name='Edge1' type='edge'";
      if (closure) os <<" closure='"<< closure <<"'";
      os <<"><item patch='1'>1</item></set></topologysets>"
         <<"</geometry><boundaryconditions>"
         <<"<dirichlet set='Edge1' comp='1'/>"
         <<"</boundaryconditions></simulation>"<< std::endl;
    }

    SIM2D sim(1);
    REQUIRE(sim.read(file.c_str()));
    REQUIRE(sim.preprocess());

    size_t fixed = 0;
    for (int n = 1; n <= sim.getSAM()->getNoNodes(); n++)
      if (sim.getSAM()->getEquation(n,1) == 0)
        ++fixed;
    return fixed;
  };

  // The generated set holds the whole edge; naming it again with a closure
  // gives up the end it names, which the generated one must not keep
  CHECK(fixedNodes(nullptr) == 5);
  CHECK(fixedNodes("start") == 4);
  CHECK(fixedNodes("open") == 3);
}


TEST_CASE("TestSIM3D.AnalyticalConditionsPerComponent")
{
  // Conditions taken from the analytical solution share one property code,
  // there being one such solution to take them from, but only where they
  // constrain the same components. The code carries those in its last six
  // digits and its uniqueness in the millions above them, so the second
  // face here is handed a code of its own before it is merged with the
  // first, and the third, on a component of its own, keeps the one it got.
  SIM3D sim(3);
  REQUIRE(sim.loadXML("<geometry><topologysets>"
                      "<set name='west' type='face'>"
                      "<item patch='1'>1</item></set>"
                      "<set name='east' type='face'>"
                      "<item patch='1'>2</item></set>"
                      "<set name='south' type='face'>"
                      "<item patch='1'>3</item></set>"
                      "</topologysets></geometry>"));
  REQUIRE(sim.loadXML("<boundaryconditions>"
                      "<dirichlet set='west' comp='12' type='anasol'/>"
                      "<dirichlet set='east' comp='12' type='anasol'/>"
                      "<dirichlet set='south' comp='3' type='anasol'/>"
                      "</boundaryconditions>"));

  std::map<int,int> code; // Local face index -> property code
  for (auto p = sim.begin_prop(); p != sim.end_prop(); ++p)
  {
    CHECK(p->pcode == Property::DIRICHLET_ANASOL);
    code[p->lindx] = p->pindx;
  }
  REQUIRE(code.size() == 3);

  // The two which constrain the same components end on the same code,
  // and that code still names those components
  CHECK(code[1] == code[2]);
  CHECK(code[1] % 1000000 == 12);

  // The one which constrains another component is not merged into them,
  // which would have left its own components unconstrained
  CHECK(code[3] != code[1]);
  CHECK(code[3] % 1000000 == 3);
}


TEST_CASE("TestSIM2D.Periodic")
{
  const char* geometry = "<geometry>"
    "<patchfile>src/SIM/Test/cylinder-shell.g2</patchfile>"
    "<refine patch='1' u='3' v='3'/>"
    "<periodic patch='1' dir='2'/>"
    "</geometry>";

  SIM2D sim(1);
  REQUIRE(sim.loadXML(geometry));
  REQUIRE(sim.createFEMmodel());
}


TEST_CASE("TestSIM2D.ProjectSolution")
{
  TestProjectSIM<SIM2D> sim({1});

  Matrix ssol;
  REQUIRE(sim.project(ssol, Vector(sim.getNoDOFs())));

  size_t n = 1;
  for (size_t j = 0; j < 2; ++j)
    for (size_t i = 0; i < 2; ++i)
      REQUIRE_THAT(ssol(1, n++), WithinRel(static_cast<Real>(i + j)));
}


TEST_CASE("TestSIM2D.ProjectSolutionMixed")
{
  TestProjectSIM<SIM2D> sim({1,1});

  Matrix ssol;
  REQUIRE(sim.project(ssol, Vector(sim.getNoDOFs())));

  size_t n = 1;
  for (size_t j = 0; j < 3; ++j)
    for (size_t i = 0; i < 3; ++i)
      REQUIRE_THAT(ssol(1, n++), WithinRel(i/2.0 + j/2.0));
}


TEST_CASE("TestSIM3D.ProjectSolution")
{
  TestProjectSIM<SIM3D> sim({1});

  Matrix ssol;
  REQUIRE(sim.project(ssol, Vector(sim.getNoDOFs())));

  size_t n = 1;
  for (size_t k = 0; k < 2; ++k)
    for (size_t j = 0; j < 2; ++j)
      for (size_t i = 0; i < 2; ++i)
        REQUIRE_THAT(ssol(1, n++), WithinRel(static_cast<Real>(i + j + k)));
}


TEST_CASE("TestSIM3D.ProjectSolutionMixed")
{
  TestProjectSIM<SIM3D> sim({1,1});

  Matrix ssol;
  REQUIRE(sim.project(ssol, Vector(sim.getNoDOFs())));

  size_t n = 1;
  for (size_t k = 0; k < 3; ++k)
    for (size_t j = 0; j < 3; ++j)
      for (size_t i = 0; i < 3; ++i)
        REQUIRE_THAT(ssol(1, n++), WithinRel(i/2.0 + j/2.0 + k/2.0));
}


TEST_CASE("TestSIM2D.InjectPatchSolution")
{
  ASMmxBase::Type = ASMmxBase::REDUCED_CONT_RAISE_BASIS1;
  ASMmxBase::itgBasis = 2;
  TestProjectSIM<SIM2D> sim({1,1});
  ASMbase* pch = sim.getPatch(1);

  Vector sol(2*sim.getNoNodes(1) + sim.getNoNodes(2));
  Vector lsol(2*sim.getNoNodes(1));
  size_t i, ofs;
  for (i = 0; i < sim.getNoNodes(1); i++)
    lsol[2*i] = lsol[2*i+1] = i+1;

  REQUIRE(sim.addMixedMADOF(1, 2));
  sim.injectPatchSolution(sol, lsol, pch, 2, 1);
  for (i = ofs = 0; i < sim.getNoNodes(1); i++, ofs += 2) {
    REQUIRE_THAT(sol[ofs], WithinRel(i+1.0));
    REQUIRE_THAT(sol[ofs+1], WithinRel(i+1.0));
  }
  for (i = 0; i < sim.getNoNodes(2); i++, ofs++)
    REQUIRE_THAT(sol[ofs], WithinAbs(0, 1e-14));

  REQUIRE(sim.addMixedMADOF(2, 2));
  Vector sol2(sim.getNoNodes(1) + 2*sim.getNoNodes(2));
  Vector lsol2(2*sim.getNoNodes(2));
  for (i = 0; i < sim.getNoNodes(2); i++)
    lsol2[2*i] = lsol2[2*i+1] = i+1;

  sim.injectPatchSolution(sol2, lsol2, pch, 2, 2);
  for (i = ofs = 0; i < sim.getNoNodes(1); i++, ofs++)
    REQUIRE_THAT(sol2[ofs], WithinAbs(0, 1e-14));

  for (i = 0; i < sim.getNoNodes(2); i++, ofs += 2) {
    REQUIRE_THAT(sol2[ofs], WithinRel(i+1.0));
    REQUIRE_THAT(sol2[ofs+1], WithinRel(i+1.0));
  }
}


TEST_CASE("TestSIM2D.ElmConnectivites")
{
  using ConnTest = std::pair<int,ASM::Discretization>;
  const ConnTest param = GENERATE(
    ConnTest{0, ASM::Spline},
    ConnTest{1, ASM::Spline}
#ifdef HAS_LRSPLINE
   ,ConnTest{0, ASM::LRSpline},
    ConnTest{1, ASM::LRSpline}
#endif
  );

  SECTION("Orient " + std::to_string(param.first) +
          (param.second == ASM::Spline ? "Spline" : "LRSpline")) {
    SIM2D sim;
    std::stringstream str;
    sim.opt.discretization = param.second;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param.first << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    auto neighs = sim.getElmConnectivities();

    using IntMat = std::vector<std::vector<int>>;
    const std::vector<IntMat> ref = {{{-1,  1, -1,  2},
                                      { 0,  8, -1,  3},
                                      {-1,  3,  0,  4},
                                      { 2, 10,  1,  5},
                                      {-1,  5,  2,  6},
                                      { 4, 12,  3,  7},
                                      {-1,  7,  4, -1},
                                      { 6, 14,  5, -1},
                                      { 1,  9, -1, 10},
                                      { 8, -1, -1, 11},
                                      { 3, 11,  8, 12},
                                      {10, -1,  9, 13},
                                      { 5, 13, 10, 14},
                                      {12, -1, 11, 15},
                                      { 7, 15, 12, -1},
                                      {14, -1, 13, -1}},

                                     {{-1,  1, -1,  2},
                                      { 0,  9, -1,  3},
                                      {-1,  3,  0,  4},
                                      { 2,  8,  1,  5},
                                      {-1,  5,  2,  6},
                                      { 4, 12,  3,  7},
                                      {-1,  7,  4, -1},
                                      { 6, 14,  5, -1},
                                      {12,  9,  3, 10},
                                      { 8, -1,  1, 11},
                                      {13, 11,  8, -1},
                                      {10, -1,  9, -1},
                                      { 5, 13,  8, 14},
                                      {12, -1, 10, 15},
                                      { 7, 15, 12, -1},
                                      {14, -1, 13, -1}}};

    REQUIRE(neighs.size() == 16);
    IntMat r = ref[param.first];
    for (size_t e = 0; e < 16; ++e) {
      if (param.second == ASM::LRSpline) {
        std::sort(r[e].begin(), r[e].end());
        auto it = r[e].begin();
        while (*it == -1) ++it;
        r[e].erase(r[e].begin(), it);
        std::sort(neighs[e].begin(), neighs[e].end());
      }
      REQUIRE(neighs[e].size() == r[e].size());
      for (size_t n = 0; n < neighs[e].size(); ++n) {
        REQUIRE(neighs[e][n] == r[e][n]);
      }
    }
  }
}


TEST_CASE("TestSIM3D.ElmConnectivities")
{
  using ConnTest = std::pair<int,ASM::Discretization>;
  const ConnTest param = GENERATE(
    ConnTest{0, ASM::Spline},
    ConnTest{1, ASM::Spline}
#ifdef HAS_LRSPLINE
   ,ConnTest{0, ASM::LRSpline},
    ConnTest{1, ASM::LRSpline}
#endif
  );

  SECTION("Orient " + std::to_string(param.first) +
          (param.second == ASM::Spline ? "Spline" : "LRSpline")) {
    SIM3D sim;
    std::stringstream str;
    sim.opt.discretization = param.second;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param.first << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    auto neighs = sim.getElmConnectivities();

    using IntMat = std::vector<std::vector<int>>;
    static std::vector<IntMat> ref = {{{-1,  1, -1,  2, -1,  4},
                                       { 0,  8, -1,  3, -1,  5},
                                       {-1,  3,  0, 16, -1,  6},
                                       { 2, 10,  1, 17, -1,  7},
                                       {-1,  5, -1,  6,  0, 32},
                                       { 4, 12, -1,  7,  1, 33},
                                       {-1,  7,  4, 20,  2, 34},
                                       { 6, 14,  5, 21,  3, 35},
                                       { 1,  9, -1, 10, -1, 12},
                                       { 8, -1, -1, 11, -1, 13},
                                       { 3, 11,  8, 24, -1, 14},
                                       {10, -1,  9, 25, -1, 15},
                                       { 5, 13, -1, 14,  8, 40},
                                       {12, -1, -1, 15,  9, 41},
                                       { 7, 15, 12, 28, 10, 42},
                                       {14, -1, 13, 29, 11, 43},
                                       {-1, 17,  2, 18, -1, 20},
                                       {16, 24,  3, 19, -1, 21},
                                       {-1, 19, 16, -1, -1, 22},
                                       {18, 26, 17, -1, -1, 23},
                                       {-1, 21,  6, 22, 16, 48},
                                       {20, 28,  7, 23, 17, 49},
                                       {-1, 23, 20, -1, 18, 50},
                                       {22, 30, 21, -1, 19, 51},
                                       {17, 25, 10, 26, -1, 28},
                                       {24, -1, 11, 27, -1, 29},
                                       {19, 27, 24, -1, -1, 30},
                                       {26, -1, 25, -1, -1, 31},
                                       {21, 29, 14, 30, 24, 56},
                                       {28, -1, 15, 31, 25, 57},
                                       {23, 31, 28, -1, 26, 58},
                                       {30, -1, 29, -1, 27, 59},
                                       {-1, 33, -1, 34,  4, 36},
                                       {32, 40, -1, 35,  5, 37},
                                       {-1, 35, 32, 48,  6, 38},
                                       {34, 42, 33, 49,  7, 39},
                                       {-1, 37, -1, 38, 32, -1},
                                       {36, 44, -1, 39, 33, -1},
                                       {-1, 39, 36, 52, 34, -1},
                                       {38, 46, 37, 53, 35, -1},
                                       {33, 41, -1, 42, 12, 44},
                                       {40, -1, -1, 43, 13, 45},
                                       {35, 43, 40, 56, 14, 46},
                                       {42, -1, 41, 57, 15, 47},
                                       {37, 45, -1, 46, 40, -1},
                                       {44, -1, -1, 47, 41, -1},
                                       {39, 47, 44, 60, 42, -1},
                                       {46, -1, 45, 61, 43, -1},
                                       {-1, 49, 34, 50, 20, 52},
                                       {48, 56, 35, 51, 21, 53},
                                       {-1, 51, 48, -1, 22, 54},
                                       {50, 58, 49, -1, 23, 55},
                                       {-1, 53, 38, 54, 48, -1},
                                       {52, 60, 39, 55, 49, -1},
                                       {-1, 55, 52, -1, 50, -1},
                                       {54, 62, 53, -1, 51, -1},
                                       {49, 57, 42, 58, 28, 60},
                                       {56, -1, 43, 59, 29, 61},
                                       {51, 59, 56, -1, 30, 62},
                                       {58, -1, 57, -1, 31, 63},
                                       {53, 61, 46, 62, 56, -1},
                                       {60, -1, 47, 63, 57, -1},
                                       {55, 63, 60, -1, 58, -1},
                                       {62, -1, 61, -1, 59, -1}},

                                      {{-1,  1, -1,  2, -1,  4}, // 0
                                       { 0, 14, -1,  3, -1,  5}, // 1
                                       {-1,  3,  0, 16, -1,  6}, // 2
                                       { 2, 12,  1, 17, -1,  7}, // 3
                                       {-1,  5, -1,  6,  0, 32}, // 4
                                       { 4, 10, -1,  7,  1, 33}, // 5
                                       {-1,  7,  4, 20,  2, 34}, // 6
                                       { 6,  8,  5, 21,  3, 35}, // 7
                                       { 7,  9, 28, 10, 42, 12}, // 8
                                       { 8, -1, 29, 11, 43, 13}, // 9
                                       { 5, 11,  8, -1, 40, 14}, // 10
                                       {10, -1,  9, -1, 41, 15}, // 11
                                       { 3, 13, 24, 14,  8, -1}, // 12
                                       {12, -1, 25, 15,  9, -1}, // 13
                                       { 1, 15, 12, -1, 10, -1}, // 14
                                       {14, -1, 13, -1, 11, -1}, // 15
                                       {-1, 17,  2, 18, -1, 20}, // 16
                                       {16, 24,  3, 19, -1, 21}, // 17
                                       {-1, 19, 16, -1, -1, 22}, // 18
                                       {18, 26, 17, -1, -1, 23}, // 19
                                       {-1, 21,  6, 22, 16, 48}, // 20
                                       {20, 28,  7, 23, 17, 49}, // 21
                                       {-1, 23, 20, -1, 18, 50}, // 22
                                       {22, 30, 21, -1, 19, 51}, // 23
                                       {17, 25, 12, 26, -1, 28}, // 24
                                       {24, -1, 13, 27, -1, 29}, // 25

                                       {19, 27, 24, -1, -1, 30}, // 26
                                       {26, -1, 25, -1, -1, 31}, // 27
                                       {21, 29,  8, 30, 24, 56}, // 28
                                       {28, -1,  9, 31, 25, 57}, // 29
                                       {23, 31, 28, -1, 26, 58}, // 30
                                       {30, -1, 29, -1, 27, 59}, // 31
                                       {-1, 33, -1, 34,  4, 36}, // 32
                                       {32, 40, -1, 35,  5, 37}, // 33
                                       {-1, 35, 32, 48,  6, 38}, // 34
                                       {34, 42, 33, 49,  7, 39}, // 35
                                       {-1, 37, -1, 38, 32, -1}, // 36
                                       {36, 44, -1, 39, 33, -1}, // 37
                                       {-1, 39, 36, 52, 34, -1}, // 38
                                       {38, 46, 37, 53, 35, -1}, // 39
                                       {33, 41, -1, 42, 10 ,44}, // 40
                                       {40, -1, -1, 43, 11, 45}, // 41
                                       {35, 43, 40, 56,  8, 46}, // 42
                                       {42, -1, 41, 57,  9, 47}, // 43
                                       {37, 45, -1, 46, 40, -1}, // 44
                                       {44, -1, -1, 47, 41, -1}, // 45
                                       {39, 47, 44, 60, 42, -1}, // 46
                                       {46, -1, 45, 61, 43, -1}, // 47
                                       {-1, 49, 34, 50, 20, 52}, // 48
                                       {48, 56, 35, 51, 21, 53}, // 49
                                       {-1, 51, 48, -1, 22, 54}, // 50
                                       {50, 58, 49, -1, 23, 55}, // 51
                                       {-1, 53, 38, 54, 48, -1}, // 52
                                       {52, 60, 39, 55, 49, -1}, // 53
                                       {-1, 55, 52, -1, 50, -1}, // 54
                                       {54, 62, 53, -1, 51, -1}, // 55
                                       {49, 57, 42, 58, 28, 60}, // 56
                                       {56, -1, 43, 59, 29, 61}, // 57
                                       {51, 59, 56, -1, 30, 62}, // 58
                                       {58, -1, 57, -1, 31, 63}, // 59
                                       {53, 61, 46, 62, 56, -1}, // 60
                                       {60, -1, 47, 63, 57, -1}, // 61
                                       {55, 63, 60, -1, 58, -1}, // 62
                                       {62, -1, 61, -1, 59, -1}}}; // 63

    REQUIRE(neighs.size() == 64);
    IntMat r = ref[param.first];
    for (size_t e = 0; e < 64; ++e) {
      if (param.second == ASM::LRSpline) {
        std::sort(r[e].begin(), r[e].end());
        auto it = r[e].begin();
        while (*it == -1) ++it;
        r[e].erase(r[e].begin(), it);
        std::sort(neighs[e].begin(), neighs[e].end());
      }
      REQUIRE(neighs[e].size() == r[e].size());
      for (size_t n = 0; n < neighs[e].size(); ++n) {
        REQUIRE(neighs[e][n] == r[e][n]);
      }
    }
  }
}


TEST_CASE("TestSIM3D.CompatibleTies")
{
  // Eight axis-aligned patches meeting in all the orientations, the faces
  // turned among them. The DOFs of a Piola mapped basis belong to the
  // parameter of the basis, which runs along some axis, either way, on each
  // patch. Two nodes in the same position whose DOFs belong to the same
  // axis are tied over a face the component along that axis is continuous
  // over, whichever basis each is on, and with the sign of the product of
  // the directions their parameters run in.
  const ASMmxBase::MixedType type = GENERATE(ASMmxBase::DIV_COMPATIBLE,
                                             ASMmxBase::CURL_COMPATIBLE);
  const bool div = type == ASMmxBase::DIV_COMPATIBLE;
  const int orient = GENERATE(range(0,17));
  const ASM::Discretization disc = GENERATE(ASM::Spline
#ifdef HAS_LRSPLINE
                                            , ASM::LRSpline
#endif
                                            );

  SECTION(std::string(div ? "Div" : "Curl") + " orient " +
          std::to_string(orient) + (disc == ASM::Spline ? "" : " LR")) {
    MixedTypeScope scope(type);
    PiolaSIM3D sim;
    sim.opt.discretization = disc;

    // The geometry of the eight cubes, with the order raised before refining
    std::ifstream in("src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient" +
                     std::to_string(orient) + ".xinp");
    std::string xml((std::istreambuf_iterator<char>(in)),
                    std::istreambuf_iterator<char>());
    const size_t start = xml.find("<geometry>");
    const size_t end = xml.find("</geometry>");
    REQUIRE(start != std::string::npos);
    REQUIRE(end != std::string::npos);
    xml = xml.substr(start, end+11-start);
    // Faces with their two parameters swapped, which pair a tangential
    // basis on one side with the other on the other side
    bool turned = false;
    for (char o = '4'; o <= '7'; ++o)
      turned |= xml.find(std::string("orient=\"") + o + "\"") != std::string::npos;
    xml.insert(xml.find("<refine"), "<raiseorder lowerpatch=\"1\" "
               "upperpatch=\"8\" u=\"1\" v=\"1\" w=\"1\"/>");
    REQUIRE(sim.loadXML(xml.c_str()));
    REQUIRE(sim.preprocess());
    const SAM* sam = sim.getSAM();

    // Each node of the vector bases by position, centre of its patch, axis
    // and direction of its DOF, and the free equation and sign the DOF
    // resolves to
    struct Node { Vec3 X, centre; int basis, axis, dir, eq, sign; };
    std::vector<Node> nodes;
    IntVec meq;
    RealArray coef;
    for (int p = 1; p <= sim.getNoPatches(); ++p) {
      const ASMbase* pch = sim.getPatch(p);
      const ASM3D* pch3 = dynamic_cast<const ASM3D*>(pch);
      REQUIRE(pch3);
      Vec3 centre;
      for (size_t n = 1; n <= pch->getNoNodes(); ++n)
        centre += pch->getCoord(n);
      centre /= pch->getNoNodes();

      size_t inod = 1;
      for (int b = 1; b <= static_cast<int>(pch->getNoBasis()); ++b) {
        // The axis the parameter of the basis runs along, and which way
        const Vec3 X0 = pch->getCoord(pch3->getCorner(-1,-1,-1,b));
        const Vec3 d = pch->getCoord(pch3->getCorner(b == 1 ? 1 : -1,
                                                     b == 2 ? 1 : -1,
                                                     b == 3 ? 1 : -1, b)) - X0;
        int axis = 1;
        for (int k = 2; k <= 3; ++k)
          if (std::fabs(d[k-1]) > std::fabs(d[axis-1]))
            axis = k;
        const int dir = d[axis-1] > 0.0 ? 1 : -1;

        for (size_t n = 0; n < pch->getNoNodes(b); ++n, ++inod) {
          if (b > 3)
            continue;

          // The equation of the DOF, negative for a constrained one
          const int idof = sam->getNodeDOFs(pch->getNodeID(inod)).first;
          REQUIRE(idof > 0);
          int eq = sam->getMEQN()[idof-1];
          int sign = 1;
          if (eq < 0) { // a slave of a constraint with a single master
            sam->getConstraint(-eq,meq,coef);
            REQUIRE(meq.size() == 1);
            REQUIRE(std::fabs(std::fabs(coef.front())-1.0) < 1.0e-12);
            eq = meq.front();
            sign = coef.front() > 0.0 ? 1 : -1;
          }
          REQUIRE(eq > 0);
          nodes.push_back({pch->getCoord(inod), centre, b, axis, dir, eq, sign});
        }
      }
    }

    size_t nshared = 0, nturned = 0;
    for (size_t i = 0; i < nodes.size(); ++i)
      for (size_t j = i+1; j < nodes.size(); ++j) {
        const Node& a = nodes[i];
        const Node& b = nodes[j];
        if (a.axis != b.axis || !a.X.equal(b.X,1.0e-8))
          continue;

        // Patches meeting over a face differ in the centre along one axis,
        // the one through the face. The component along it is continuous
        // over it for an H(div) pair, the others for an H(curl) pair.
        int ndiff = 0, through = 0;
        for (int k = 1; k <= 3; ++k)
          if (std::fabs(a.centre[k-1]-b.centre[k-1]) > 1.0e-8)
            ++ndiff, through = k;
        if (ndiff != 1 || (div ? a.axis != through : a.axis == through))
          continue;

        INFO("Axis " << a.axis << " at " << a.X);
        REQUIRE(a.eq == b.eq);
        REQUIRE(a.sign*b.sign == a.dir*b.dir);
        ++nshared;
        nturned += a.basis != b.basis;
      }

    // Some nodes have to be shared, or the test checks nothing
    REQUIRE(nshared > 0);
    if (turned && !div)
      REQUIRE(nturned > 0);
  }
}


TEST_CASE("TestSIM2D.LeftHandedPatch")
{
  // The second of the two squares is given in a left-hand system, and the
  // handedness check turns its v direction round to correct it. The edge it
  // shares with the first is the one it was given as, and the connection is
  // made over the edge that one has become.
  const char* geometry =
    "<geometry>"
    "  <patchfile>src/ASM/Test/refdata/square-2-left-handed.g2</patchfile>"
    "  <raiseorder lowerpatch=\"1\" upperpatch=\"2\" u=\"1\" v=\"1\"/>"
    "  <topology>"
    "    <connection master=\"1\" medge=\"4\" slave=\"2\" sedge=\"4\"/>"
    "  </topology>"
    "</geometry>";

  SECTION("A mixed model connects over the corrected edge") {
    SIM2D sim({2,1},true);
    REQUIRE(sim.loadXML(geometry));
    REQUIRE(sim.preprocess());
  }

  // What such a basis carries is measured along the directions it was given
  // in, and the correction leaves it nothing to measure it by
  SECTION("A Piola mapped basis is not tied over a corrected patch") {
    MixedTypeScope scope(ASMmxBase::DIV_COMPATIBLE);
    PiolaSIM2D sim(true);
    REQUIRE(!sim.loadXML(geometry));
  }
}


TEST_CASE("TestSIM2D.UnmatchedParametrization")
{
  // The degrees of freedom of a Piola mapped basis measure their quantity
  // over the parameter domain, so two patches covering the edge they share
  // by parameters of different lengths carry it with a factor between them
  // which the connection has no place for, and are not connected over it.
  const char* geometry =
    "<geometry>"
    "  <patchfile>src/ASM/Test/refdata/square-2-stretched.g2</patchfile>"
    "  <raiseorder lowerpatch=\"1\" upperpatch=\"2\" u=\"1\" v=\"1\"/>"
    "  <topology>"
    "    <connection master=\"1\" medge=\"2\" slave=\"2\" sedge=\"1\"/>"
    "  </topology>"
    "</geometry>";

  // The second basis is the one a curl compatible pair ties over this edge
  const char* tangential =
    "<geometry>"
    "  <patchfile>src/ASM/Test/refdata/square-2-stretched.g2</patchfile>"
    "  <raiseorder lowerpatch=\"1\" upperpatch=\"2\" u=\"1\" v=\"1\"/>"
    "  <topology>"
    "    <connection master=\"1\" medge=\"2\" slave=\"2\" sedge=\"1\""
    " basis=\"2\"/>"
    "  </topology>"
    "</geometry>";

  // The same pair of squares, the second of them stretched across the edge
  // they share instead of along it, tied on the basis of the direction
  // which runs across that edge
  const char* acrossNormal =
    "<geometry>"
    "  <patchfile>src/ASM/Test/refdata/square-2-wide.g2</patchfile>"
    "  <raiseorder lowerpatch=\"1\" upperpatch=\"2\" u=\"1\" v=\"1\"/>"
    "  <topology>"
    "    <connection master=\"1\" medge=\"2\" slave=\"2\" sedge=\"1\""
    " basis=\"1\"/>"
    "  </topology>"
    "</geometry>";

  // and on the basis of the one which runs along it
  const char* across =
    "<geometry>"
    "  <patchfile>src/ASM/Test/refdata/square-2-wide.g2</patchfile>"
    "  <raiseorder lowerpatch=\"1\" upperpatch=\"2\" u=\"1\" v=\"1\"/>"
    "  <topology>"
    "    <connection master=\"1\" medge=\"2\" slave=\"2\" sedge=\"1\""
    " basis=\"2\"/>"
    "  </topology>"
    "</geometry>";

  SECTION("Div compatible") {
    MixedTypeScope scope(ASMmxBase::DIV_COMPATIBLE);
    PiolaSIM2D sim;
    REQUIRE(!sim.loadXML(geometry));
  }

  // A curl compatible basis is tied over the edges it runs along rather than
  // over the one it stands normal to, and the lengths which matter are the
  // ones along the edge there too
  SECTION("Curl compatible") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    PiolaSIM2D sim;
    REQUIRE(!sim.loadXML(tangential));
  }

  // The edge itself is all a circulation along it carries, so the lengths
  // the two patches are parametrized over across it are theirs to choose
  SECTION("Curl compatible across the edge") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    PiolaSIM2D sim;
    REQUIRE(sim.loadXML(across));
  }

  // The circulation along the other parameter is a length across the edge,
  // and the two do measure that one alike
  SECTION("Curl compatible along the parameter across the edge") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    PiolaSIM2D sim;
    REQUIRE(!sim.loadXML(acrossNormal));
  }

  // and a flux along the edge passes an area the length across it makes
  SECTION("Div compatible along the edge") {
    MixedTypeScope scope(ASMmxBase::DIV_COMPATIBLE);
    PiolaSIM2D sim;
    REQUIRE(!sim.loadXML(across));
  }

  // The nodes of a basis which does not follow the parametrization hold
  // values of their own, which the parametrization is nothing to
  SECTION("One basis") {
    SIM2D sim(1);
    REQUIRE(sim.loadXML(geometry));
    REQUIRE(sim.preprocess());
  }
}


TEST_CASE("TestSIM3D.UnmatchedParametrization")
{
  // Two cubes meeting over a face normal to the first parameter, the second
  // of them covering the face by a third parameter of twice the length. A
  // curl compatible basis is a circulation along the parameter of the basis,
  // and carries the length of that parameter and of no other.
  auto&& geometry = [](const std::string& file, int basis)
  {
    return "<geometry>"
           "  <patchfile>src/ASM/Test/refdata/" + file + "</patchfile>"
           "  <raiseorder lowerpatch=\"1\" upperpatch=\"2\""
           " u=\"1\" v=\"1\" w=\"1\"/>"
           "  <topology>"
           "    <connection master=\"1\" mface=\"2\" slave=\"2\""
           " sface=\"1\" basis=\"" + std::to_string(basis) + "\"/>"
           "  </topology>"
           "</geometry>";
  };

  const std::string stretched = "cube-2-stretched.g2";

  SECTION("Curl compatible along the parameter which matches") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    PiolaSIM3D sim;
    REQUIRE(sim.loadXML(geometry(stretched,2).c_str()));
  }

  SECTION("Curl compatible along the parameter which does not") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    PiolaSIM3D sim;
    REQUIRE(!sim.loadXML(geometry(stretched,3).c_str()));
  }

  // A divergence compatible basis is a flux through the face, and is divided
  // by the area of it, which both of the lengths along it make
  SECTION("Div compatible through the face") {
    MixedTypeScope scope(ASMmxBase::DIV_COMPATIBLE);
    PiolaSIM3D sim;
    REQUIRE(!sim.loadXML(geometry(stretched,1).c_str()));
  }

  // The same two cubes, the second of them covering the face by a second
  // parameter of twice the length and a third of half it: the same area,
  // divided between the two directions the other way
  const std::string skewed = "cube-2-skewed.g2";

  SECTION("Div compatible over an area the two divide differently") {
    MixedTypeScope scope(ASMmxBase::DIV_COMPATIBLE);
    PiolaSIM3D sim;
    REQUIRE(sim.loadXML(geometry(skewed,1).c_str()));
  }

  // A circulation is no area, and measures the one parameter it runs along
  SECTION("Curl compatible along a parameter of that area") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    PiolaSIM3D sim;
    REQUIRE(!sim.loadXML(geometry(skewed,2).c_str()));
  }
}


TEST_CASE("TestSIM2D.CompatibleTies")
{
  // Four axis-aligned patches meeting in all the orientations, the edges
  // turned among them. The DOFs of a Piola mapped basis belong to the
  // parameter of the basis, which runs along some axis, either way, on each
  // patch. Two nodes in the same position whose DOFs belong to the same axis
  // are tied over an edge the component along that axis is continuous over,
  // whichever basis each is on, and with the sign of the product of the
  // directions their parameters run in.
  const ASMmxBase::MixedType type = GENERATE(ASMmxBase::DIV_COMPATIBLE,
                                             ASMmxBase::CURL_COMPATIBLE);
  const bool div = type == ASMmxBase::DIV_COMPATIBLE;
  const int orient = GENERATE(0,1);

  SECTION(std::string(div ? "Div" : "Curl") + " orient " +
          std::to_string(orient)) {
    MixedTypeScope scope(type);
    PiolaSIM2D sim;

    // The geometry of the four squares, with the order raised before refining
    std::ifstream in("src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient"
                     + std::to_string(orient) + ".xinp");
    std::string xml((std::istreambuf_iterator<char>(in)),
                    std::istreambuf_iterator<char>());
    const size_t start = xml.find("<geometry>");
    const size_t end = xml.find("</geometry>");
    REQUIRE(start != std::string::npos);
    REQUIRE(end != std::string::npos);
    xml = xml.substr(start, end+11-start);
    const bool turned = hasTurnedEdge(xml);
    xml.insert(xml.find("<refine"), "<raiseorder lowerpatch=\"1\" "
               "upperpatch=\"4\" u=\"1\" v=\"1\"/>");
    REQUIRE(sim.loadXML(xml.c_str()));
    REQUIRE(sim.preprocess());
    const SAM* sam = sim.getSAM();

    // Each node of the vector bases by position, centre of its patch, axis
    // and direction of its DOF, and the free equation and sign the DOF
    // resolves to
    struct Node { Vec3 X, centre; int basis, axis, dir, eq, sign; };
    std::vector<Node> nodes;
    IntVec meq;
    RealArray coef;
    for (int p = 1; p <= sim.getNoPatches(); ++p) {
      const ASMbase* pch = sim.getPatch(p);
      const ASM2D* pch2 = dynamic_cast<const ASM2D*>(pch);
      REQUIRE(pch2);
      Vec3 centre;
      for (size_t n = 1; n <= pch->getNoNodes(); ++n)
        centre += pch->getCoord(n);
      centre /= pch->getNoNodes();

      size_t inod = 1;
      for (int b = 1; b <= static_cast<int>(pch->getNoBasis()); ++b) {
        // The axis the parameter of the basis runs along, and which way
        const Vec3 X0 = pch->getCoord(pch2->getCorner(-1,-1,b));
        const Vec3 d = pch->getCoord(pch2->getCorner(b == 1 ? 1 : -1,
                                                     b == 2 ? 1 : -1, b)) - X0;
        const int axis = std::fabs(d[1]) > std::fabs(d[0]) ? 2 : 1;
        const int dir = d[axis-1] > 0.0 ? 1 : -1;

        for (size_t n = 0; n < pch->getNoNodes(b); ++n, ++inod) {
          if (b > 2)
            continue;

          // The equation of the DOF, negative for a constrained one
          const int idof = sam->getNodeDOFs(pch->getNodeID(inod)).first;
          REQUIRE(idof > 0);
          int eq = sam->getMEQN()[idof-1];
          int sign = 1;
          if (eq < 0) { // a slave of a constraint with a single master
            sam->getConstraint(-eq,meq,coef);
            REQUIRE(meq.size() == 1);
            REQUIRE(std::fabs(std::fabs(coef.front())-1.0) < 1.0e-12);
            eq = meq.front();
            sign = coef.front() > 0.0 ? 1 : -1;
          }
          REQUIRE(eq > 0);
          nodes.push_back({pch->getCoord(inod), centre, b, axis, dir, eq, sign});
        }
      }
    }

    size_t nshared = 0, nturned = 0;
    for (size_t i = 0; i < nodes.size(); ++i)
      for (size_t j = i+1; j < nodes.size(); ++j) {
        const Node& a = nodes[i];
        const Node& b = nodes[j];
        if (a.axis != b.axis || !a.X.equal(b.X,1.0e-8))
          continue;

        // Patches meeting over an edge differ in the centre along one axis,
        // the one through the edge. The component along it is continuous
        // over it for an H(div) pair, the other for an H(curl) pair.
        int ndiff = 0, through = 0;
        for (int k = 1; k <= 2; ++k)
          if (std::fabs(a.centre[k-1]-b.centre[k-1]) > 1.0e-8)
            ++ndiff, through = k;
        if (ndiff != 1 || (div ? a.axis != through : a.axis == through))
          continue;

        INFO("Axis " << a.axis << " at " << a.X);
        REQUIRE(a.eq == b.eq);
        REQUIRE(a.sign*b.sign == a.dir*b.dir);
        ++nshared;
        nturned += a.basis != b.basis;
      }

    // Some nodes have to be shared, or the test checks nothing. A turned edge
    // is what pairs one basis with another, and an aligned one never does.
    REQUIRE(nshared > 0);
    REQUIRE((nturned > 0) == turned);
  }
}
