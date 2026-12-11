//==============================================================================
//!
//! \file TestDomainDecomposition.C
//!
//! \date Mar 29 2016
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for domain decomposition related partitioning for structured models.
//!
//==============================================================================

#include "DomainDecomposition.h"
#include "SAM.h"
#include "ASMbase.h"
#include "ASMmxBase.h"
#include "IntegrandBase.h"
#include "SIM2D.h"
#include "SIM3D.h"
#include "readIntVec.h"

#include "Catch2Support.h"

#include <memory>
#include <numeric>


namespace {

template<class Dim>
class TestGlobalLMSIM : public Dim {
public:
  TestGlobalLMSIM(unsigned char n1) : Dim(n1) {}
  TestGlobalLMSIM(const std::vector<unsigned char>& nf) : Dim(nf) {}

protected:
  bool preprocessBeforeAsmInit(int& nnod)
  {
    ++nnod;
    for (int p = 1; p <= this->getNoPatches(); ++p) {
      int idx = this->getLocalPatchIndex(p);
      if (idx > 0)
        this->getPatch(idx)->addGlobalLagrangeMultipliers({nnod}, 1);
    }

    return true;
  }
};


static void check_intvectors_equal (const IntVec& A, const IntVec& B)
{
  REQUIRE(A.size() == B.size());
  for (size_t i = 0; i < A.size(); i++)
    REQUIRE(A[i] == B[i]);
}


//! \brief Sets the type of mixed spaces, and restores the old one on exit.
class MixedTypeScope
{
public:
  //! \brief The constructor sets the type.
  explicit MixedTypeScope(ASMmxBase::MixedType type)
    : oldType(ASMmxBase::Type), oldItgBasis(ASMmxBase::itgBasis)
  {
    ASMmxBase::Type = type;
  }

  //! \brief The destructor restores the old type.
  ~MixedTypeScope()
  {
    ASMmxBase::Type = oldType;
    ASMmxBase::itgBasis = oldItgBasis;
  }

private:
  ASMmxBase::MixedType oldType; //!< The type to restore
  char oldItgBasis; //!< The integration basis to restore
};


//! \brief An integrand asking for the covariant Piola mapping only.
class CovariantIntegrand : public IntegrandBase
{
public:
  //! \brief The constructor forwards to the base class.
  explicit CovariantIntegrand(int dim) : IntegrandBase(dim) {}

  //! \brief The fields are carried to the physical ones by the mapping.
  int getIntegrandType() const override { return Integrand::COVARIANT; }
};


//! \brief A simulator whose patches are Piola mapped.
template<class Dim>
class PiolaSIM : public Dim
{
public:
  //! \brief The constructor installs the integrand.
  explicit PiolaSIM(const std::vector<unsigned char>& nf) : Dim(nf)
  {
    this->myProblem = new CovariantIntegrand(Dim::dimension);
  }
};


// Checks which nodes of a compatible pair are shared over patches. Every
// process contributes the nodes of its patches, by position, basis, patch
// centre, global node number, global equation number, and the solver block
// and global equation number in it. Nodes of one basis in the same position
// are expected to share their numbers exactly when they are joined by a chain
// of patches meeting over a face (edge in 2D) which the basis is continuous
// over: the one the component runs through for an H(div) pair, the others for
// an H(curl) pair, and none for the last basis. The patches are axis-aligned,
// so the axis they meet over is the parameter direction through the face.

template<class Sim>
void checkCompatibleTies (const Sim& sim, bool div)
{
  const ProcessAdm& adm = sim.getProcessAdm();
  const size_t nsd = sim.getNoSpaceDim();
  const IntVec& mlgn = adm.dd.getMLGN();
  const SAM* sam = sim.getSAM();

  // position, centre, basis, global node, global equation, block, equation
  constexpr int nval = 11;
  RealArray loc;
  for (int p = 1; p <= sim.getNoPatches(); ++p) {
    const int pidx = sim.getLocalPatchIndex(p);
    if (pidx < 1)
      continue;

    const ASMbase* pch = sim.getPatch(pidx);
    Vec3 centre;
    for (size_t n = 1; n <= pch->getNoNodes(); ++n)
      centre += pch->getCoord(n);
    centre /= pch->getNoNodes();

    size_t inod = 1;
    for (size_t b = 1; b <= pch->getNoBasis(); ++b)
      for (size_t n = 0; n < pch->getNoNodes(b); ++n, ++inod) {
        const Vec3 X = pch->getCoord(inod);
        const int node = pch->getNodeID(inod);
        const int eq = sam->getEquation(node,1);
        REQUIRE(eq > 0);

        // The block of the equation, and its global number in that block
        int block = 0, beq = 0;
        for (size_t k = 1; k <= adm.dd.getNoBlocks() && block == 0; ++k)
          if (const auto it = adm.dd.getG2LEQ(k).find(eq);
              it != adm.dd.getG2LEQ(k).end()) {
            block = k;
            beq = adm.dd.getGlobalEq(it->second, k);
          }
        REQUIRE((adm.dd.getNoBlocks() == 0 || block > 0));

        loc.insert(loc.end(), {X.x, X.y, X.z, centre.x, centre.y, centre.z,
                               static_cast<double>(b),
                               static_cast<double>(mlgn[node-1]),
                               static_cast<double>(adm.dd.getGlobalEq(eq)),
                               static_cast<double>(block),
                               static_cast<double>(beq)});
      }
  }

  int nloc = loc.size();
  IntVec sizes(adm.getNoProcs());
  MPI_Allgather(&nloc, 1, MPI_INT, sizes.data(), 1, MPI_INT,
                *adm.getCommunicator());
  IntVec displ(sizes.size(), 0);
  std::partial_sum(sizes.begin(), sizes.end()-1, displ.begin()+1);
  RealArray glob(displ.back()+sizes.back());
  MPI_Allgatherv(loc.data(), nloc, MPI_DOUBLE, glob.data(), sizes.data(),
                 displ.data(), MPI_DOUBLE, *adm.getCommunicator());

  const size_t nnod = glob.size() / nval;
  auto val = [&glob](size_t i, int j) { return glob[i*nval+j]; };
  auto same = [&val](size_t i, size_t j, int ofs) {
    for (int d = 0; d < 3; ++d)
      if (std::fabs(val(i,ofs+d)-val(j,ofs+d)) > 1.0e-8)
        return false;
    return true;
  };

  // Groups the nodes of one basis in one position
  std::vector<std::vector<size_t>> groups;
  std::vector<bool> grouped(nnod, false);
  for (size_t i = 0; i < nnod; ++i)
    if (!grouped[i]) {
      groups.push_back({i});
      for (size_t j = i+1; j < nnod; ++j)
        if (!grouped[j] && val(i,6) == val(j,6) && same(i,j,0)) {
          groups.back().push_back(j);
          grouped[j] = true;
        }
    }

  size_t nshared = 0;
  for (const std::vector<size_t>& group : groups) {
    if (group.size() < 2)
      continue;

    // Joins the patches meeting over a face the basis is continuous over
    const size_t b = val(group.front(),6);
    std::vector<size_t> cls(group.size());
    std::iota(cls.begin(), cls.end(), 0);
    auto find = [&cls](size_t i) {
      while (cls[i] != i) i = cls[i];
      return i;
    };
    for (size_t i = 0; i < group.size(); ++i)
      for (size_t j = i+1; j < group.size(); ++j) {
        int ndiff = 0;
        size_t axis = 0;
        for (size_t d = 0; d < 3; ++d)
          if (std::fabs(val(group[i],3+d)-val(group[j],3+d)) > 1.0e-8)
            ++ndiff, axis = d+1;
        if (ndiff == 1 && b <= nsd && (div ? b == axis : b != axis))
          cls[find(i)] = find(j);
      }

    for (size_t i = 0; i < group.size(); ++i)
      for (size_t j = i+1; j < group.size(); ++j) {
        INFO("Basis " << b << " at (" << val(group[i],0) << ","
             << val(group[i],1) << "," << val(group[i],2) << ")");
        const bool tied = find(i) == find(j);
        REQUIRE((val(group[i],7) == val(group[j],7)) == tied);
        REQUIRE((val(group[i],8) == val(group[j],8)) == tied);
        REQUIRE(val(group[i],9) == val(group[j],9));
        if (val(group[i],9) > 0.0) // in a solver block
          REQUIRE((val(group[i],10) == val(group[j],10)) == tied);
        nshared += tied;
      }
  }

  // Some nodes have to be shared, or the test checks nothing
  REQUIRE(nshared > 0);
}

}


TEST_CASE("TestDomainDecomposition.Corner2D")
{
  const int param = GENERATE(0,1);

  SECTION("Corner " + std::to_string(param)) {
    std::string file = "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_corner";
    if (param == 1)
      file += "_fail.xinp";
    else
      file += ".xinp";

    SIM2D sim;
    REQUIRE(sim.read(file.c_str()));

    if (param == 0) {
      REQUIRE(sim.preprocess());
      const ProcessAdm& adm = sim.getProcessAdm();
      std::stringstream str;
      str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_corner_nodes";
      str << adm.getProcId() << ".ref";
      IntVec B = readIntVector(str.str());
      check_intvectors_equal(adm.dd.getMLGN(), B);
    } else
      REQUIRE(!sim.preprocess());
  }
}


TEST_CASE("TestDomainDecomposition.Corner2DLR")
{
  const int param = GENERATE(0,1);

  SECTION("Corner " + std::to_string(param)) {
    std::stringstream str;
    std::string file = "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_corner";
    if (param == 1)
      file += "_fail.xinp";
    else
      file += ".xinp";

    SIM2D sim;
    sim.opt.discretization = ASM::LRSpline;
    REQUIRE(sim.read(file.c_str()));

    if (param == 0) {
      REQUIRE(sim.preprocess());
      const ProcessAdm& adm = sim.getProcessAdm();
      std::stringstream str;
      str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_cornerLR_nodes";
      str << adm.getProcId() << ".ref";
      IntVec B = readIntVector(str.str());
      check_intvectors_equal(adm.dd.getMLGN(), B);
    } else
      REQUIRE(!sim.preprocess());
  }
}


TEST_CASE("TestDomainDecomposition.NumberingFailure")
{
  // The numbering fails on the process of patch 2, the second in the chain
  // of exchanges. It has to finish them, or the later processes hang, and
  // all the processes have to fail.
  const std::string what = GENERATE("node", "eq");

  SECTION(what) {
    SIM2D sim(1);
    REQUIRE(sim.read(("src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_" +
                      what + "_mismatch.xinp").c_str()));
    REQUIRE(!sim.preprocess());
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasis2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim(2);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 9);
    const std::vector<int> maxeqs {16, 26, 36, 44};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
    REQUIRE(adm.dd.getMaxDOF() == 2*adm.dd.getMaxNode());
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasis2DLR")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim(2);
    sim.opt.discretization = ASM::LRSpline;
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_LR_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 9);
    const std::vector<int> maxeqs {16, 26, 36, 44};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasisPeriodic2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim(2);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_periodic";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_periodic";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 9);
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasisGlobalLM2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    TestGlobalLMSIM<SIM2D> sim(2);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param<< "_eqs" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    if (adm.getProcId() == 0)
      B.push_back(17);
    else {
      for (int& it : B)
        if (it > 16)
          ++it;
      B.push_back(17);
    }
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasisBlockEqsComponent2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim(3);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_components_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(1), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_components_orient";
    str << param << "_block2_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(2), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasis2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim({2,2});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 25);
    REQUIRE(sam->getNoDOFs() == 50);
    const std::vector<int> maxeqs {48, 81, 114, 140};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
    REQUIRE(adm.dd.getMinDOF() == 2*(adm.dd.getMinNode()-1)+1);
    REQUIRE(adm.dd.getMaxDOF() == 2*adm.dd.getMaxNode());
  }
}


TEST_CASE("TestDomainDecompositionSetupMixedBasis2DLR")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim({2,2});
    sim.opt.discretization = ASM::LRSpline;
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_LR_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 25);
    REQUIRE(sam->getNoDOFs() == 50);
    const std::vector<int> maxeqs {48, 81, 114, 140};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasisPeriodic2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim({2,2});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_periodic";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_periodic";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 25);
    REQUIRE(sam->getNoDOFs() == 50);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_periodic";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasisBlockEqsBasis2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    SIM2D sim({2,2});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_basis_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(0), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_basis_orient";
    str << param << "_block1_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(1), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_basis_orient";
    str << param << "_block2_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(2), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasisBlockEqsBasisGlobalLM2D")
{
  const int param = GENERATE(0,1);

  SECTION("Orient " + std::to_string(param)) {
    TestGlobalLMSIM<SIM2D> sim({2,2});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_basis_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_mixed_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    if (adm.getProcId() == 0)
      B.push_back(49);
    else {
      for (int& it : B)
        if (it > 48)
          ++it;
      B.push_back(49);
    }
    check_intvectors_equal(adm.dd.getMLGEQ(0), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_basis_orient";
    str << param << "_block1_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(1), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_blocks_basis_orient";
    str << param << "_block2_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    if (adm.getProcId() == 0)
      B.push_back(19);
    else {
      for (int& it : B)
        if (it > 18)
          ++it;
      B.push_back(19);
    }
    check_intvectors_equal(adm.dd.getMLGEQ(2), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasis3D")
{
  const int param = GENERATE(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16);

  SECTION("Orient " + std::to_string(param)) {
    SIM3D sim(3);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 45);
    const std::vector<int> maxeqs {111, 195, 254, 300};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
    REQUIRE(adm.dd.getMaxDOF() == 3*adm.dd.getMaxNode());
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasisLR3D")
{
  const int param = GENERATE(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16);

  SECTION("Orient " + std::to_string(param)) {
    SIM3D sim(3);
    sim.opt.discretization = ASM::LRSpline;
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_LR_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 45);
    const std::vector<int> maxeqs {111, 195, 254, 300};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
  }
}


TEST_CASE("TestDomainDecompositionSetupSingleBasisPeriodic3D")
{
  const int param = GENERATE(0,1,2);

  SECTION("Orient " + std::to_string(param)) {
    SIM3D sim(3);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_periodic";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_periodic";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupSingleBasisBlockEqsComponent3D")
{
  const int param = 0;

  SECTION("Orient " + std::to_string(param)) {
    SIM3D sim(4);
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_blocks_components_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(1), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(2), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasis3D")
{
  const int param = 0;

  SECTION("Orient " + std::to_string(param)) {
    SIM3D sim({3,1});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_orient";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    const SAM* sam = sim.getSAM();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_mixed_orient";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);
    REQUIRE(sam->getNoNodes() == 157);
    const std::vector<int> maxeqs {337, 607, 828, 1007};
    REQUIRE(adm.dd.getMaxEq() == maxeqs[adm.getProcId()]);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_mixed_orient";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasisPeriodic3D")
{
  const int param = GENERATE(0,1,2);

  SECTION("Orient " + std::to_string(param)) {
    SIM3D sim({1,1});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_periodic";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_mixed_periodic";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());

    check_intvectors_equal(adm.dd.getMLGN(), B);
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_mixed_periodic";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
  }
}


TEST_CASE("TestDomainDecomposition.SetupMixedBasisPeriodicLM3D")
{
  const int param = 0;

  SECTION("Orient " + std::to_string(param)) {
    TestGlobalLMSIM<SIM3D> sim({1,1});
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_periodiclm";
    str << param << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));
    REQUIRE(sim.preprocess());

    const ProcessAdm& adm = sim.getProcessAdm();
    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_mixed_periodiclm";
    str << param << "_nodes" << adm.getProcId() << ".ref";
    IntVec B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGN(), B);

    str.str("");
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_mixed_periodiclm";
    str << param << "_eqs" << adm.getProcId() << ".ref";
    B = readIntVector(str.str());
    check_intvectors_equal(adm.dd.getMLGEQ(), B);
  }
}


TEST_CASE("TestDomainDecomposition.Corner3D")
{
  const int param = GENERATE(0,1);

  SECTION(param == 0 ? "Success" : "Failure") {
    SIM3D sim;
    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_corner";
    if (param > 0)
      str << "_fail";
    str << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));

    if (param < 1) {
      REQUIRE(sim.preprocess());
      const ProcessAdm& adm = sim.getProcessAdm();
      str.str("");
      str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_corner_nodes";
      str << adm.getProcId() << ".ref";
      IntVec B = readIntVector(str.str());
      check_intvectors_equal(adm.dd.getMLGN(), B);
    } else
      REQUIRE(!sim.preprocess());
  }
}


TEST_CASE("TestDomainDecomposition.Corner3DLR")
{
  const int param = GENERATE(0,1);

  SECTION(param == 0 ? "Success" : "Failure") {
    SIM3D sim;
    sim.opt.discretization = ASM::LRSpline;

    std::stringstream str;
    str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_corner";
    if (param > 0)
      str << "_fail";
    str << ".xinp";
    REQUIRE(sim.read(str.str().c_str()));

    if (param < 1) {
      REQUIRE(sim.preprocess());
      const ProcessAdm& adm = sim.getProcessAdm();
      str.str("");
      str << "src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_cornerLR_nodes";
      str << adm.getProcId() << ".ref";
      IntVec B = readIntVector(str.str());
      check_intvectors_equal(adm.dd.getMLGN(), B);
    } else
      REQUIRE(!sim.preprocess());
  }
}


TEST_CASE("TestDomainDecomposition.CompatibleBases2D")
{
  const ASMmxBase::MixedType type = GENERATE(ASMmxBase::DIV_COMPATIBLE,
                                             ASMmxBase::CURL_COMPATIBLE);
  const bool div = type == ASMmxBase::DIV_COMPATIBLE;

  const bool blocks = GENERATE(false, true);

  SECTION(std::string(div ? "Div" : "Curl") + (blocks ? " blocks" : "")) {
    MixedTypeScope scope(type);
    SIM2D sim(std::vector<unsigned char>{1,1,1});
    REQUIRE(sim.read("src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_compatible.xinp"));
    if (blocks) // one solver block for each basis
      REQUIRE(sim.loadXML("<linearsolver><block basis=\"1\"/><block basis=\"2\"/><block basis=\"3\"/></linearsolver>"));
    REQUIRE(sim.preprocess());
    REQUIRE(sim.getProcessAdm().dd.getNoBlocks() == (blocks ? 3 : 0));
    checkCompatibleTies(sim, div);
  }
}


TEST_CASE("TestDomainDecomposition.CompatibleBases3D")
{
  const ASMmxBase::MixedType type = GENERATE(ASMmxBase::DIV_COMPATIBLE,
                                             ASMmxBase::CURL_COMPATIBLE);
  const bool div = type == ASMmxBase::DIV_COMPATIBLE;

  const bool blocks = GENERATE(false, true);

  SECTION(std::string(div ? "Div" : "Curl") + (blocks ? " blocks" : "")) {
    MixedTypeScope scope(type);
    SIM3D sim(std::vector<unsigned char>{1,1,1,1});
    REQUIRE(sim.read("src/ASM/Test/refdata/DomainDecomposition_MPI_3D_4_compatible.xinp"));
    if (blocks) // one solver block for each basis
      REQUIRE(sim.loadXML("<linearsolver><block basis=\"1\"/><block basis=\"2\"/><block basis=\"3\"/><block basis=\"4\"/></linearsolver>"));
    REQUIRE(sim.preprocess());
    REQUIRE(sim.getProcessAdm().dd.getNoBlocks() == (blocks ? 4 : 0));
    checkCompatibleTies(sim, div);
  }
}


TEST_CASE("TestDomainDecomposition.CompatibleReversed2D")
{
  // A Piola mapped pair is tied with a change of sign over the reversed
  // interface, which the ghost connections can not express. Without the
  // mapping the bases are tied as they are.
  const bool piola = GENERATE(false, true);

  SECTION(piola ? "Piola" : "Plain") {
    MixedTypeScope scope(ASMmxBase::CURL_COMPATIBLE);
    const std::vector<unsigned char> nf {1,1,1};
    std::unique_ptr<SIM2D> sim(piola ? new PiolaSIM<SIM2D>(nf) : new SIM2D(nf));
    REQUIRE(sim->read("src/ASM/Test/refdata/DomainDecomposition_MPI_2D_4_compatible_reversed.xinp"));
    REQUIRE(sim->preprocess() != piola);
    if (!piola)
      checkCompatibleTies(*sim, false);
  }
}
