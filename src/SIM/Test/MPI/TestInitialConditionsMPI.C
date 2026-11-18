//==============================================================================
//!
//! \file TestInitialConditionsMPI.C
//!
//! \date Dec 10 2026
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests initial conditions of a partitioned model.
//!
//==============================================================================

#include "SIM2D.h"
#include "ASMbase.h"
#include "ASMmxBase.h"
#include "IntegrandBase.h"
#include "ProcessAdm.h"

#include "Catch2Support.h"

#include <numeric>

using Catch::Matchers::WithinAbs;


namespace {

//! \brief An integrand over a pair whose velocity bases are Piola mapped.
class PiolaIntegrand : public IntegrandBase
{
public:
  //! \brief The constructor forwards to the base class.
  explicit PiolaIntegrand(int dim) : IntegrandBase(dim) {}

  //! \brief The velocity is carried to the physical field by the mapping.
  int getIntegrandType() const override { return Integrand::CONTRAVARIANT; }

  //! \brief Returns the number of primary fields, basis by basis.
  size_t getNoFields(int fld) const override
  {
    return fld == 0 ? 3 : (fld < 4 ? 1 : 0);
  }

  //! \brief Names the field, which is what the condition asks for it by.
  std::string getField1Name(size_t, const char* prefix) const override
  {
    return prefix ? std::string(prefix) + " u" : "u";
  }
};


//! \brief A Piola mapped pair over a sheared patch of two by two elements.
//! \details The mapping is X = u (2,0) + v (1,3), affine and not the
//! identity. Asked to, the simulator deals the elements out to the ranks,
//! which is what a partitioned model does to a patch.
class PiolaSIM : public SIM2D
{
public:
  //! \brief Builds the pair and registers the solution.
  //! \param[in] partition Whether to deal the elements out to the ranks
  //! \details Without it the simulator is put on a communicator of its own,
  //! since a model on the world communicator is partitioned for itself the
  //! moment there is more than one rank, which is the very thing the one
  //! built without it is there to be compared against.
  explicit PiolaSIM(bool partition) : SIM2D(CharVec{1,1,1}),
      oldType(ASMmxBase::Type), oldItgBasis(ASMmxBase::itgBasis)
  {
    if (!partition)
      adm = ProcessAdm();

    ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
    myProblem = new PiolaIntegrand(2);
    REQUIRE(this->loadXML("<geometry><patches>"
                          "200 1 0 0|2 0|4 3|0 0 0 0.5 1 1 1|4 3|"
                          "0 0 0 0.5 1 1 1|"
                          "0 0|0.5 0|1.5 0|2 0|"
                          "0.25 0.75|0.75 0.75|1.75 0.75|2.25 0.75|"
                          "0.75 2.25|1.25 2.25|2.25 2.25|2.75 2.25|"
                          "1 3|1.5 3|2.5 3|3 3|"
                          "</patches></geometry>"));

    // The fit is solved as a projection is, so it is given the same solver.
    // The mass matrix of the mapped bases is symmetric and positive definite
    // and the conjugate gradients PETSc brings itself solve it to as many
    // digits as are asked for, where a direct solver would want a package
    // the build need not have.
    REQUIRE(this->loadXML("<linearsolver class='petsc' l2class='petsc'"
                          " verbosity='0'><type>cg</type><pc>jacobi</pc>"
                          "<rtol>1e-14</rtol><maxits>1000</maxits>"
                          "</linearsolver>"));

    if (partition)
    {
      IntVec elms;
      for (int e = adm.getProcId(); e < 4; e += adm.getNoProcs())
        elms.push_back(e);
      adm.dd.setElms(elms,"");
    }

    REQUIRE(this->preprocess());
    sol.resize(this->getNoDOFs());
    std::fill(sol.begin(),sol.end(),-1.0);
    this->registerField("solution",sol);
  }

  //! \brief The destructor leaves the mixed settings as it found them.
  virtual ~PiolaSIM()
  {
    ASMmxBase::Type = oldType;
    ASMmxBase::itgBasis = oldItgBasis;
  }

  //! \brief Returns the name the writer puts on the bases.
  std::string getName() const override { return "Piola"; }

  Vector sol; //!< The solution of the pair

private:
  ASMmxBase::MixedType oldType; //!< The mixed type the pair was built over
  char oldItgBasis; //!< The integration basis it was built over
};

}


TEST_CASE("TestInitialConditions.PiolaMappedVelocityPartitioned")
{
  // A field which pulls back to (x^3,y^3), which the mapped bases do not
  // carry: the fit then draws on every element, and a rank fitting its own
  // elements apart from the others would not come out at the same thing
  const char* u = "<initialcondition field='solution' type='expression'"
                  " basis='1'>(x*x*x + 0.5*y*y*y)/3</initialcondition>";
  const char* v = "<initialcondition field='solution' type='expression'"
                  " basis='2'>0.5*y*y*y</initialcondition>";

  PiolaSIM whole(false);
  REQUIRE(!whole.getProcessAdm().dd.isPartitioned());
  REQUIRE(whole.loadXML(u));
  REQUIRE(whole.loadXML(v));
  REQUIRE(whole.setInitialConditions());

  PiolaSIM parts(true);
  REQUIRE(parts.getProcessAdm().dd.isPartitioned());
  REQUIRE(parts.loadXML(u));
  REQUIRE(parts.loadXML(v));
  REQUIRE(parts.setInitialConditions());

  const size_t nv = whole.getNoNodes(1) + whole.getNoNodes(2);
  REQUIRE(parts.sol.size() == whole.sol.size());
  REQUIRE(nv > 0);
  for (size_t n = 0; n < nv; n++)
  {
    CAPTURE(n);
    REQUIRE(whole.sol[n] != -1.0);
    REQUIRE_THAT(parts.sol[n], WithinAbs(whole.sol[n], 1.0e-10));
  }
}
