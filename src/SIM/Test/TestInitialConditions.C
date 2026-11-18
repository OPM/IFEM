//==============================================================================
//!
//! \file TestInitialConditions.C
//!
//! \date Apr 6 2016
//!
//! \author Timo van Opstal / NTNU
//!
//! \brief Tests initial condition handling.
//!
//==============================================================================

#include "SIM2D.h"
#include "Function.h"

#include "Catch2Support.h"


class TestSIM : public SIM2D
{
public:
  TestSIM() : SIM2D(4) {}
  const InitialCondVec& getIC() const { return myICs.begin()->second; }
};


TEST_CASE("TestInitialConditions.Parse")
{
  const char* geo = "<geometry><topologysets>"
    "<set name='left' type='edge'><item patch='1'>1</item></set>"
    "<set name='right' type='edge'><item patch='1'>2</item></set>"
    "<set name='bottom' type='edge'><item patch='1'>3</item></set>"
    "</topologysets></geometry>";

  const char* dbc = "<boundaryconditions>"
    "<dirichlet set='left' comp='1'>1</dirichlet>"
    "<dirichlet set='right' component='2'>2</dirichlet>"
    "<dirichlet set='bottom' comp='3' component='-3'>3</dirichlet>"
    "<dirichlet set='bottom' component='-4' comp='4'>4</dirichlet>"
    "</boundaryconditions>";

  TestSIM sim;
  REQUIRE(sim.loadXML(geo));
  REQUIRE(sim.loadXML(dbc));
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression' comp='1'>1</initialcondition>"));
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression' component='2'>2</initialcondition>"));
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression' comp='3' component='-3'>3</initialcondition>"));
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression' component='-4' comp='4'>4</initialcondition>"));

  // Recognize both comp and component attributes and correct priority
  // Boundary conditions
  for (int i = 1; i <= 4; i++)
    CHECK(static_cast<double>(i) == (*sim.getSclFunc(i))(Vec3()));

  // Initial conditions
  for (const SIMinput::ICInfo& info : sim.getIC())
    switch (info.component)
      {
      case 1:
        CHECK(info.function == "1");
        break;
      case 2:
        CHECK(info.function == "2");
        break;
      case 3:
        CHECK(info.function == "3");
        break;
      case 4:
        CHECK(info.function == "4");
        break;
      default:
        std::cerr <<" *** ICInfo: Invalid component, "<< info.component << std::endl;
        CHECK(false);
      }
}


#ifdef HAS_HDF5

#include "ASMbase.h"
#include "ASMmxBase.h"
#include "DataExporter.h"
#include "HDF5Writer.h"
#include "IntegrandBase.h"
#include "ProcessAdm.h"

#include <filesystem>

namespace {

//! \brief Carries nothing but the field count the writer asks it for.
class FieldIntegrand : public IntegrandBase
{
public:
  //! \brief The constructor records how many fields a node holds.
  FieldIntegrand(int dim, unsigned char nf) : IntegrandBase(dim), myNF(nf) {}

  //! \brief Returns the number of primary fields, on the one basis there is.
  size_t getNoFields(int fld) const override { return fld < 2 ? myNF : 0; }

  //! \brief Names the field, which is what the condition asks for it by.
  std::string getField1Name(size_t, const char* prefix) const override
  {
    return prefix ? std::string(prefix) + " u" : "u";
  }

private:
  unsigned char myNF; //!< Number of fields on the basis
};


//! \brief A simulator over the unit square carrying one basis of \a nf fields.
class FieldSIM : public SIM2D
{
public:
  //! \brief Builds the model and registers the solution under "solution".
  //! \param[in] nf Number of fields on the basis
  //! \param[in] name What the writer names the basis after
  //! \param[in] nLag Number of global Lagrange multipliers to carry
  FieldSIM(unsigned char nf, const char* name, int nLag = 0)
    : SIM2D(nf), myName(name), myNLag(nLag)
  {
    myProblem = new FieldIntegrand(2,nf);
    REQUIRE(this->createDefaultModel());
    REQUIRE(this->preprocess());
    sol.resize(this->getNoDOFs());
    this->registerField("solution",sol);
  }

  //! \brief Returns the name the writer puts on the basis.
  std::string getName() const override { return myName; }

  Vector sol; //!< The field an initial condition is read onto

protected:
  //! \brief Hangs the multipliers off every patch, as a constraint does.
  bool preprocessBeforeAsmInit(int& nnod) override
  {
    for (int i = 0; i < myNLag; i++)
      for (int p = 1; p <= this->getNoPatches(); p++)
        if (int lp = this->getLocalPatchIndex(p); lp > 0)
          this->getPatch(lp)->addGlobalLagrangeMultipliers({++nnod},1);

    return true;
  }

private:
  std::string myName; //!< What the writer names the basis after
  int         myNLag; //!< Number of global Lagrange multipliers
};


//! \brief A simulator over the unit square carrying two bases of one field.
class MixedFieldSIM : public SIM2D
{
public:
  //! \brief Builds the mixed model and registers the solution.
  MixedFieldSIM() : SIM2D(CharVec{1,1})
  {
    myProblem = new FieldIntegrand(2,1);
    REQUIRE(this->createDefaultModel());
    REQUIRE(this->preprocess());
    sol.resize(this->getNoDOFs());
    this->registerField("solution",sol);
  }

  //! \brief Returns the name the writer puts on the bases.
  std::string getName() const override { return "Mx"; }

  Vector sol; //!< The solution of the mixed model
};


//! \brief An integrand over a pair whose velocity bases are Piola mapped.
//! \details Each of the first two bases carries one component of the mapped
//! velocity and the third the pressure, as a div-compatible pair does.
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


//! \brief A simulator over a parallelogram carrying a Piola mapped pair.
//! \details The mapping is X = u (2,0) + v (1,3), so the adjugate of its
//! Jacobian is [[3,-1],[0,2]] and a velocity constant in the physical
//! components pulls back to one constant in the parameters, which the
//! mapped bases carry exactly. The degree is the lowest a compatible pair
//! is built over, the control points evenly spaced so that the mapping is
//! the affine one all the same.
class PiolaSIM : public SIM2D
{
public:
  //! \brief Builds the pair and registers the solution.
  //! \param[in] gauss The quadrature rule to ask for, none for the default
  explicit PiolaSIM(const char* gauss = nullptr) : SIM2D(CharVec{1,1,1}),
               oldType(ASMmxBase::Type), oldItgBasis(ASMmxBase::itgBasis)
  {
    ASMmxBase::Type = ASMmxBase::DIV_COMPATIBLE;
    myProblem = new PiolaIntegrand(2);
    REQUIRE(this->loadXML("<geometry><patches>200 1 0 0|2 0|3 3|"
                          "0 0 0 1 1 1|3 3|0 0 0 1 1 1|"
                          "0 0|1 0|2 0|0.5 1.5|1.5 1.5|2.5 1.5|1 3|2 3|3 3|"
                          "</patches></geometry>"));
    if (gauss)
      REQUIRE(this->loadXML((std::string("<discretization>") + gauss +
                             "</discretization>").c_str()));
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


//! \brief Removes the file it names when it goes out of scope.
class ScratchFile
{
public:
  //! \brief The constructor puts the file in the directory for temporaries.
  //! \param[in] name What to call it, without a suffix
  explicit ScratchFile(const char* name)
    : myStem((std::filesystem::temp_directory_path() / name).string()) {}
  //! \brief The destructor removes the file, whether it was written or not.
  ~ScratchFile()
  {
    std::error_code ignored;
    std::filesystem::remove(myStem + ".hdf5", ignored);
  }

  //! \brief No copying, since the copy would remove the original's file.
  ScratchFile(const ScratchFile&) = delete;
  //! \brief No assigning, for the reason there is no copying.
  ScratchFile& operator=(const ScratchFile&) = delete;

  //! \brief Returns the name without its suffix, which is what both ends take.
  const std::string& stem() const { return myStem; }

private:
  std::string myStem; //!< Path of the file without its suffix
};

} // anonymous namespace


TEST_CASE("TestInitialConditions.PlaceFewerComponentsThanTheBasis")
{
  ScratchFile out("TestInitialConditions_place");

  // A stored field of two components, each node holding a pair which says
  // where it came from and which of the two it is
  {
    FieldSIM src(2,"Src");
    for (size_t n = 0; 2*n < src.sol.size(); n++) {
      src.sol[2*n]   = 1.0 + n;
      src.sol[2*n+1] = 100.0 + n;
    }

    ProcessAdm adm;
    DataExporter exporter(true,1);
    exporter.registerWriter(new HDF5Writer(out.stem(),adm));
    REQUIRE(exporter.registerField("u","primary",DataExporter::SIM,
                                   DataExporter::PRIMARY));
    REQUIRE(exporter.setFieldValue("u",&src,&src.sol));
    REQUIRE(exporter.dumpTimeLevel());
  }

  // Said nothing about where they go, so they go first and the rest of the
  // node keeps what it had
  const std::string head = "<initialcondition field='solution' file='" +
                           out.stem() + "' file_basis='Src-1' file_field='u'"
                           " file_level='0'";
  {
    FieldSIM dst(3,"Dst");
    std::fill(dst.sol.begin(),dst.sol.end(),-1.0);
    REQUIRE(dst.loadXML((head + "/>").c_str()));
    REQUIRE(dst.setInitialConditions());

    REQUIRE(dst.sol.size() == 3*dst.getNoNodes());
    for (size_t n = 0; n < dst.getNoNodes(); n++) {
      REQUIRE_THAT(dst.sol[3*n],   WithinAbs(1.0 + n,   1.0e-13));
      REQUIRE_THAT(dst.sol[3*n+1], WithinAbs(100.0 + n, 1.0e-13));
      REQUIRE_THAT(dst.sol[3*n+2], WithinAbs(-1.0,      1.0e-13));
    }
  }

  // The component the condition names is where the first of them goes
  {
    FieldSIM dst(3,"Dst");
    std::fill(dst.sol.begin(),dst.sol.end(),-1.0);
    REQUIRE(dst.loadXML((head + " comp='2'/>").c_str()));
    REQUIRE(dst.setInitialConditions());

    for (size_t n = 0; n < dst.getNoNodes(); n++) {
      REQUIRE_THAT(dst.sol[3*n],   WithinAbs(-1.0,      1.0e-13));
      REQUIRE_THAT(dst.sol[3*n+1], WithinAbs(1.0 + n,   1.0e-13));
      REQUIRE_THAT(dst.sol[3*n+2], WithinAbs(100.0 + n, 1.0e-13));
    }
  }

  // Two components from the third of three do not fit, and that is an error
  // rather than a write past the end of the node
  {
    FieldSIM dst(3,"Dst");
    REQUIRE(dst.loadXML((head + " comp='3'/>").c_str()));
    REQUIRE(!dst.setInitialConditions());
  }

  // A field which fills the basis exactly leaves no room to be offset, and
  // an offset asked for anyway is refused rather than quietly dropped
  {
    FieldSIM dst(2,"Dst");
    REQUIRE(dst.loadXML((head + " comp='2'/>").c_str()));
    REQUIRE(!dst.setInitialConditions());
  }

  // The same field without an offset is what that basis is for
  {
    FieldSIM dst(2,"Dst");
    std::fill(dst.sol.begin(),dst.sol.end(),-1.0);
    REQUIRE(dst.loadXML((head + "/>").c_str()));
    REQUIRE(dst.setInitialConditions());
    for (size_t n = 0; n < dst.getNoNodes(); n++) {
      REQUIRE_THAT(dst.sol[2*n],   WithinAbs(1.0 + n,   1.0e-13));
      REQUIRE_THAT(dst.sol[2*n+1], WithinAbs(100.0 + n, 1.0e-13));
    }
  }

  // A model of one basis answers for basis zero too, and the stored basis
  // is a basis of its own whatever the condition names, so asking for zero
  // is the same read
  {
    FieldSIM dst(2,"Dst");
    std::fill(dst.sol.begin(),dst.sol.end(),-1.0);
    REQUIRE(dst.loadXML((head + " basis='0'/>").c_str()));
    REQUIRE(dst.setInitialConditions());
    for (size_t n = 0; n < dst.getNoNodes(); n++) {
      REQUIRE_THAT(dst.sol[2*n],   WithinAbs(1.0 + n,   1.0e-13));
      REQUIRE_THAT(dst.sol[2*n+1], WithinAbs(100.0 + n, 1.0e-13));
    }
  }
}


TEST_CASE("TestInitialConditions.ReadOntoABasisCarryingMultipliers")
{
  ScratchFile out("TestInitialConditions_lagrange");

  // Three components to the node, which is what the reader's basis holds
  {
    FieldSIM src(3,"Src");
    for (size_t n = 0; 3*n < src.sol.size(); n++) {
      src.sol[3*n]   = 1.0 + n;
      src.sol[3*n+1] = 100.0 + n;
      src.sol[3*n+2] = 200.0 + n;
    }

    ProcessAdm adm;
    DataExporter exporter(true,1);
    exporter.registerWriter(new HDF5Writer(out.stem(),adm));
    REQUIRE(exporter.registerField("u","primary",DataExporter::SIM,
                                   DataExporter::PRIMARY));
    REQUIRE(exporter.setFieldValue("u",&src,&src.sol));
    REQUIRE(exporter.dumpTimeLevel());
  }

  // The multipliers are nodes of the patch but carry no field, so counting
  // them in would make the three components read as two
  FieldSIM dst(3,"Dst",2);
  std::fill(dst.sol.begin(),dst.sol.end(),-1.0);
  const size_t nnod = dst.getNoNodes(1);
  REQUIRE(dst.sol.size() > 3*nnod); // the multipliers are in there too

  REQUIRE(dst.loadXML(("<initialcondition field='solution' file='" +
                       out.stem() + "' file_basis='Src-1' file_field='u'"
                       " file_level='0' basis='0'/>").c_str()));
  REQUIRE(dst.setInitialConditions());

  for (size_t n = 0; n < nnod; n++) {
    REQUIRE_THAT(dst.sol[3*n],   WithinAbs(1.0 + n,   1.0e-13));
    REQUIRE_THAT(dst.sol[3*n+1], WithinAbs(100.0 + n, 1.0e-13));
    REQUIRE_THAT(dst.sol[3*n+2], WithinAbs(200.0 + n, 1.0e-13));
  }
}


TEST_CASE("TestInitialConditions.ReadOntoAFieldOfItsOwn")
{
  ScratchFile out("TestInitialConditions_own");

  // One value to the node, which is what a field a solver carries alongside
  // its solution rather than within it holds
  {
    FieldSIM src(1,"Src");
    for (size_t n = 0; n < src.sol.size(); n++)
      src.sol[n] = 1.0 + n;

    ProcessAdm adm;
    DataExporter exporter(true,1);
    exporter.registerWriter(new HDF5Writer(out.stem(),adm));
    REQUIRE(exporter.registerField("u","primary",DataExporter::SIM,
                                   DataExporter::PRIMARY));
    REQUIRE(exporter.setFieldValue("u",&src,&src.sol));
    REQUIRE(exporter.dumpTimeLevel());
  }

  // The basis of the reader holds two fields, but the vector read onto is one
  // of its own with a single value to the node, and that is its layout
  FieldSIM dst(2,"Dst");
  Vector scalar(dst.getNoNodes(1));
  std::fill(scalar.begin(),scalar.end(),-1.0);
  dst.registerField("scalar",scalar);

  REQUIRE(dst.loadXML(("<initialcondition field='scalar' file='" + out.stem() +
                       "' file_basis='Src-1' file_field='u'"
                       " file_level='0'/>").c_str()));
  REQUIRE(dst.setInitialConditions());

  REQUIRE(scalar.size() == dst.getNoNodes(1));
  for (size_t n = 0; n < scalar.size(); n++)
    REQUIRE_THAT(scalar[n], WithinAbs(1.0 + n, 1.0e-13));

  // A mixed patch takes a vector apart over the degrees of freedom of the
  // whole solution, so a vector of the field's own is refused there rather
  // than read past both ends
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;
  MixedFieldSIM mx;
  Vector own(mx.getNoNodes(1));
  mx.registerField("own",own);

  REQUIRE(mx.loadXML(("<initialcondition field='own' file='" + out.stem() +
                      "' file_basis='Src-1' file_field='u'"
                      " file_level='0'/>").c_str()));
  REQUIRE(!mx.setInitialConditions());
}


TEST_CASE("TestInitialConditions.FunctionOntoAFieldOfItsOwn")
{
  // A function onto a field of its own, with one value to the node, of a
  // basis holding two fields, of no component, which is the first, as the
  // wall distance of a turbulence model is given beside its two unknowns
  FieldSIM sim(2,"Own");
  Vector scalar(sim.getNoNodes(1));
  std::fill(scalar.begin(),scalar.end(),-1.0);
  sim.registerField("scalar",scalar);
  REQUIRE(sim.loadXML("<initialcondition field='scalar' type='expression'>"
                      "x+2*y</initialcondition>"));

  // And the second component of the solution, keeping the first
  std::fill(sim.sol.begin(),sim.sol.end(),-1.0);
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " comp='2'>3*x</initialcondition>"));
  REQUIRE(sim.setInitialConditions());

  REQUIRE(scalar.size() == sim.getNoNodes(1));
  for (size_t n = 0; n < scalar.size(); n++) {
    const Vec4 X = sim.getNodeCoord(n+1);
    CAPTURE(n, X.x, X.y);
    REQUIRE_THAT(scalar[n], WithinAbs(X.x + 2.0*X.y, 1.0e-13));
    REQUIRE(sim.sol[2*n] == -1.0);
    REQUIRE_THAT(sim.sol[2*n+1], WithinAbs(3.0*X.x, 1.0e-13));
  }

  // A mixed patch takes a vector apart over the degrees of freedom of the
  // whole solution, so a vector of the field's own is refused there
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;
  MixedFieldSIM mx;
  Vector own(mx.getNoNodes(1));
  mx.registerField("own",own);
  REQUIRE(mx.loadXML("<initialcondition field='own' type='expression'>x"
                     "</initialcondition>"));
  REQUIRE(!mx.setInitialConditions());
}


TEST_CASE("TestInitialConditions.FunctionOntoMoreComponentsThanTheBasis")
{
  // A function onto the second component of a field of its own with two
  // values to the node, of a basis holding one field, keeping the first
  FieldSIM sim(1,"More");
  Vector own(2*sim.getNoNodes(1));
  std::fill(own.begin(),own.end(),-1.0);
  sim.registerField("own",own);
  REQUIRE(sim.loadXML("<initialcondition field='own' type='expression'"
                      " comp='2'>3*x</initialcondition>"));
  REQUIRE(sim.setInitialConditions());

  for (size_t n = 0; 2*n < own.size(); n++) {
    const Vec4 X = sim.getNodeCoord(n+1);
    CAPTURE(n, X.x);
    REQUIRE(own[2*n] == -1.0);
    REQUIRE_THAT(own[2*n+1], WithinAbs(3.0*X.x, 1.0e-13));
  }
}


TEST_CASE("TestInitialConditions.FunctionOntoAComponentTheFieldLacks")
{
  // The second component of a field of its own with one value to the node
  // is refused, rather than written onto its only one
  FieldSIM sim(2,"Lacks");
  Vector scalar(sim.getNoNodes(1));
  sim.registerField("scalar",scalar);
  REQUIRE(sim.loadXML("<initialcondition field='scalar' type='expression'"
                      " comp='2'>x</initialcondition>"));
  REQUIRE(!sim.setInitialConditions());
}


TEST_CASE("TestInitialConditions.FunctionOntoAPiolaMappedVelocity")
{
  // The components of the physical velocity, one to each mapped basis
  PiolaSIM sim;
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='1'>1</initialcondition>"));
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='2'>2</initialcondition>"));
  REQUIRE(sim.setInitialConditions());

  // The adjugate of the Jacobian against it, which is what the bases carry:
  // (3*1 - 1*2, 2*2), and not the (1,2) the velocity itself reads
  const size_t n1 = sim.getNoNodes(1);
  const size_t n2 = sim.getNoNodes(2);
  REQUIRE(sim.sol.size() > n1 + n2);
  for (size_t n = 0; n < n1; n++)
    REQUIRE_THAT(sim.sol[n], WithinAbs(1.0, 1.0e-10));
  for (size_t n = n1; n < n1 + n2; n++)
    REQUIRE_THAT(sim.sol[n], WithinAbs(4.0, 1.0e-10));

  // The pressure is no part of the field the mapping carries
  for (size_t n = n1 + n2; n < sim.sol.size(); n++)
    REQUIRE(sim.sol[n] == -1.0);
}


TEST_CASE("TestInitialConditions.FunctionOntoOneMappedComponent")
{
  // A component left out is zero, the fit being over the whole velocity
  PiolaSIM sim;
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='2'>2</initialcondition>"));
  REQUIRE(sim.setInitialConditions());

  const size_t n1 = sim.getNoNodes(1);
  const size_t n2 = sim.getNoNodes(2);
  for (size_t n = 0; n < n1; n++)
    REQUIRE_THAT(sim.sol[n], WithinAbs(-2.0, 1.0e-10));
  for (size_t n = n1; n < n1 + n2; n++)
    REQUIRE_THAT(sim.sol[n], WithinAbs(4.0, 1.0e-10));
}


TEST_CASE("TestInitialConditions.FunctionOntoAMappedComponentThePairLacks")
{
  // The second component of a mapped basis which carries one is no part of
  // the velocity, and is left to the path which places a component of a
  // basis rather than gathered into the fit over the mapped ones
  PiolaSIM sim;
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='2' comp='2'>2</initialcondition>"));
  REQUIRE(sim.setInitialConditions());

  for (size_t n = 0; n < sim.getNoNodes(1); n++)
    REQUIRE(sim.sol[n] == -1.0);
}


TEST_CASE("TestInitialConditions.FunctionOntoAPiolaFieldOfItsOwn")
{
  // A field of its own is not laid out over the bases of the pair, and the
  // injection of the fit indexes it as if it were, so it is refused
  PiolaSIM sim;
  Vector own(sim.getNoNodes(1));
  std::fill(own.begin(),own.end(),-1.0);
  sim.registerField("own",own);
  REQUIRE(sim.loadXML("<initialcondition field='own' type='expression'"
                      " basis='1'>1</initialcondition>"));
  REQUIRE(!sim.setInitialConditions());

  for (double v : own)
    REQUIRE(v == -1.0);
}


TEST_CASE("TestInitialConditions.FunctionOntoAMappedBasisWhichCannotBeRead")
{
  // A component left out of the fit is zero, so one which is given and
  // cannot be read must stop the run rather than pass for the same thing
  PiolaSIM sim;
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='1'>1|2</initialcondition>"));
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='2'>2</initialcondition>"));
  REQUIRE(!sim.setInitialConditions());

  for (double v : sim.sol)
    REQUIRE(v == -1.0);
}


TEST_CASE("TestInitialConditions.FunctionOntoThePressureOfAPiolaPair")
{
  // The pressure is on no mapped basis, so it is placed as on any pair
  PiolaSIM sim;
  REQUIRE(sim.loadXML("<initialcondition field='solution' type='expression'"
                      " basis='3'>x+2*y</initialcondition>"));
  REQUIRE(sim.setInitialConditions());

  const size_t nv = sim.getNoNodes(1) + sim.getNoNodes(2);
  for (size_t n = 0; n < nv; n++)
    REQUIRE(sim.sol[n] == -1.0);
  for (size_t n = nv; n < sim.sol.size(); n++)
    REQUIRE(sim.sol[n] != -1.0);
}


TEST_CASE("TestInitialConditions.TheFitIsIntegratedOverTheMappedBases")
{
  // A rule asked for by the order of the integration basis is the order of
  // the pressure, which is below the bases the fit is taken over. This
  // field pulls back to (x^3,y^3), which those bases do not carry, so the
  // fit is one and not an interpolation, and both sides of it are
  // polynomials the rule of the mapped bases integrates exactly. What the
  // fit gives is then what a finer rule gives, which a rule of the pressure
  // basis does not: there it is integrated short, and on this one element
  // it has fewer points than the mapped bases have functions.
  const char* u = "<initialcondition field='solution' type='expression'"
                  " basis='1'>(x*x*x + 0.5*y*y*y)/3</initialcondition>";
  const char* v = "<initialcondition field='solution' type='expression'"
                  " basis='2'>0.5*y*y*y</initialcondition>";

  PiolaSIM coarse("<nGauss default='0'/>");
  REQUIRE(coarse.loadXML(u));
  REQUIRE(coarse.loadXML(v));
  REQUIRE(coarse.setInitialConditions());

  PiolaSIM fine("<nGauss>6</nGauss>");
  REQUIRE(fine.loadXML(u));
  REQUIRE(fine.loadXML(v));
  REQUIRE(fine.setInitialConditions());

  const size_t nv = coarse.getNoNodes(1) + coarse.getNoNodes(2);
  REQUIRE(fine.sol.size() == coarse.sol.size());
  for (size_t n = 0; n < nv; n++)
  {
    CAPTURE(n);
    REQUIRE(coarse.sol[n] != -1.0);
    REQUIRE_THAT(coarse.sol[n], WithinAbs(fine.sol[n], 1.0e-10));
  }
}


TEST_CASE("TestInitialConditions.ReadOntoAMixedBasisNamingNone")
{
  ScratchFile out("TestInitialConditions_mixed");

  {
    FieldSIM src(1,"Src");
    for (size_t n = 0; n < src.sol.size(); n++)
      src.sol[n] = 1.0 + n;

    ProcessAdm adm;
    DataExporter exporter(true,1);
    exporter.registerWriter(new HDF5Writer(out.stem(),adm));
    REQUIRE(exporter.registerField("u","primary",DataExporter::SIM,
                                   DataExporter::PRIMARY));
    REQUIRE(exporter.setFieldValue("u",&src,&src.sol));
    REQUIRE(exporter.dumpTimeLevel());
  }

  // Each basis of a mixed patch is packed with its own field count, so a
  // condition naming no basis has no one layout to be read over, and is
  // refused rather than laid out over a count which fits none of them
  ASMmxBase::Type = ASMmxBase::FULL_CONT_RAISE_BASIS1;
  MixedFieldSIM mx;

  REQUIRE(mx.loadXML(("<initialcondition field='solution' file='" +
                      out.stem() + "' file_basis='Src-1' file_field='u'"
                      " file_level='0' basis='0'/>").c_str()));
  REQUIRE(!mx.setInitialConditions());
}


#endif
