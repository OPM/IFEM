// $Id$
//==============================================================================
//!
//! \file SIMbase.C
//!
//! \date Dec 08 2009
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Base class for NURBS-based FEM simulators.
//!
//==============================================================================

#include "SIMbase.h"
#include "SIMoptions.h"
#include "ASMmxBase.h"
#include "ASMs2DC1.h"
#ifdef HAS_PETSC
#include "SAMpatchPETSc.h"
#else
#include "SAMpatch.h"
#endif
#include "IntegrandBase.h"
#include "FiniteElement.h"
#include "GaussQuadrature.h"
#include "GlobalIntegral.h"
#include "LocalIntegral.h"
#include "Integrand.h"
#include "AlgEqSystem.h"
#include "ReactionsOnly.h"
#include "SystemMatrix.h"
#include "LinSolParams.h"
#include "EigSolver.h"
#include "GlbNorm.h"
#include "GlbL2projector.h"
#include "ElmNorm.h"
#include "AnaSol.h"
#include "TensorFunction.h"
#include "Vec3Oper.h"
#include "Utilities.h"
#include "Profiler.h"
#include "IFEM.h"
#include <fstream>
#ifdef SP_DEBUG
#include <cassert>
#endif


bool SIMbase::preserveNOrder  = false;
bool SIMbase::ignoreDirichlet = false;


SIMbase::SIMbase (IntegrandBase* itg) : g2l(&myGlb2Loc)
{
  nsd = 3;
  myProblem = itg;
  mySol = nullptr;
  myEqSys = nullptr;
  mySam = nullptr;
  mySolParams = nullptr;
  myGl2Params = nullptr;
  dualField = nullptr;
  isRefined = lagMTOK = fixZeros = false;
  nGlbNodes = nGlPatches = 0;
  nIntGP = nBouGP = 0;
  nDofS = 0;
  mdFlag = 0;
  extEnergy = 0.0;

  MPCLess::compareSlaveDofOnly = true; // to avoid multiple slave definitions
}


SIMbase::~SIMbase ()
{
#ifdef SP_DEBUG
  IFEM::cout <<"\nEntering SIMbase destructor"<< std::endl;
#endif

  for (IntegrandMap::value_type& itg : myInts)
    if (itg.second != myProblem)
      delete itg.second;

  delete myProblem;
  delete mySol;
  if (mdFlag <= 1)
  {
    delete myEqSys;
    delete mySam;
  }
  delete mySolParams;
  delete myGl2Params;

  for (ASMbase* patch : myModel)
    delete patch;

  myModel.clear();
  this->SIMbase::clearProperties();

#ifdef SP_DEBUG
  IFEM::cout <<"Leaving SIMbase destructor"<< std::endl;
#endif
}


/*!
  This method adds profiling to the virtual read() method.
*/

bool SIMbase::readModel (const char* fileName)
{
  PROFILE1("Model input");
  return this->read(fileName);
}


void SIMbase::clearProperties ()
{
  delete dualField;
  dualField = nullptr;

  for (ASMbase* patch : myModel)
    patch->clear(true); // retain the geometry only

  for (auto& i2 : myScalars)
    delete i2.second;
  for (auto& i3 : myVectors)
    delete i3.second;
  for (auto& i4 : myTracs)
    delete i4.second;
  for (FunctionBase* f : extrFunc)
    delete f;

  nGlbNodes = 0;
  myPatches.clear();
  myGlb2Loc.clear();
  myScalars.clear();
  myVectors.clear();
  myTracs.clear();
  myProps.clear();
  myInts.clear();
  extrFunc.clear();
  extraMADOFs.clear();
  adm.dd.clear();
}


int SIMbase::getLocalPatchIndex (int patchNo) const
{
  if (patchNo < 1 || (patchNo > nGlPatches && nGlPatches > 0))
  {
    std::cerr <<" *** SIMbase::getLocalPatchIndex: Patch number "<< patchNo
              <<" is out of range [1,"<< nGlPatches <<"]."<< std::endl;
    return -1;
  }
  else if (myPatches.empty() || nProc == 1)
    return patchNo;

  for (size_t i = 0; i < myPatches.size(); i++)
    if (myPatches[i] == patchNo)
      return 1+i;

  return 0;
}


ASMbase* SIMbase::getPatch (int idx, bool glbIndex) const
{
  int pid = glbIndex ? this->getLocalPatchIndex(idx) : idx;
  return pid > 0 && (size_t)pid <= myModel.size() ? myModel[pid-1] : nullptr;
}


#if SP_DEBUG > 2
namespace {
void printNodalConnectivity (const ASM::PatchVec& model, std::ostream& os)
{
  typedef std::pair<int,int> Ipair;
  typedef std::vector<Ipair> Ipairs;
  std::map<int,Ipairs> nodeInfo;
  for (ASMbase* pch : model)
    if (!pch->empty())
      for (size_t n = 1; n <= pch->getNoNodes(); n++)
        nodeInfo[pch->getNodeID(n)].emplace_back(pch->idx,n);

  for (const std::pair<const int,Ipairs>& node : nodeInfo)
    if (node.second.size() > 1)
    {
      os <<"\nConnectivity for node "<< node.first <<":";
      for (const Ipair& n : node.second)
        os <<" P"<< n.first+1 <<","<< n.second;
    }

  os << std::endl;
}
}
#endif


bool SIMbase::preprocessA ()
{
  if (myProblem)
    myInts.emplace(0,myProblem);

  if (mySol)
    mySol->setupSecondarySolutions();

  return true;
}


bool SIMbase::preprocessC (const IntVec& ignored, bool fixDup, double time0)
{
  if (myModel.empty())
    return true; // Empty simulator, nothing to preprocess

  if (mySam && !isRefined)
  {
    std::cerr <<" *** SIMbase::preprocess: Logic error, invoked more than once"
              <<" for "<< (myHeading.empty() ? this->getName() : myHeading)
              <<"."<< std::endl;
    return false;
  }

  PROFILE1("Model preprocessing");

  static int substep = 10;
  this->printHeading(substep);

  // Perform some sub-class specific pre-preprocessing, if any
  if (!this->preprocessA())
    return false;

  // Create the classical FE data structures
  if (!this->createFEMmodel('Y'))
    return false;

  // Erase all patches that should be ignored in the analysis
  for (int idx : ignored)
  {
    ASMbase* pch = this->getPatch(idx);
    if (pch) pch->clear();
  }

  // Convert node sets to internal node indices
  for (ASMbase* pch : myModel)
    if (!pch->empty())
      pch->convertNodeSets();

  // If material properties are specified for at least one patch, assign the
  // property code 999999 to all patches with no material property code yet
  PatchVec patches;
  for (const Property& p : myProps)
    if (p.pcode == Property::MATERIAL)
      if (ASMbase* pch = this->getPatch(p.patch); pch && !pch->empty())
        patches.push_back(pch);

  if (!patches.empty())
    for (size_t i = 0; i < myModel.size(); i++)
      if (std::find(patches.begin(),patches.end(),myModel[i]) == patches.end())
        myProps.push_back(Property(Property::MATERIAL,999999,i+1,
                                   myModel[i]->getNoParamDim()));

  if (fixDup)
  {
    // Check for duplicated nodes (missing topology)
    int nDupl = 0;
    std::map<Vec3,int> globalNodes;
    for (ASMbase* pch : myModel)
      if (!pch->empty())
      {
        IFEM::cout <<"   * Checking Patch "<< pch->idx+1 << std::endl;
        for (size_t node = 1; node <= pch->getNoNodes(); node++)
        {
          Vec3 X(pch->getCoord(node));
          std::map<Vec3,int>::const_iterator xit = globalNodes.find(X);
          if (xit == globalNodes.end())
            globalNodes.emplace(X,pch->getNodeID(node));
          else if (pch->mergeNodes(node,xit->second))
          {
            nDupl++;
            myDupNodes.insert(xit->second);
          }
        }
      }
    if (nDupl > 0)
      IFEM::cout <<"   * "<< nDupl <<" duplicated nodes merged."<< std::endl;
  }

#if SP_DEBUG > 2
  printNodalConnectivity(myModel,std::cout);
#endif

  // Renumber the nodes to account for resolved patch topology
  if (!nGlbNodes) nGlbNodes = this->renumberNodes(fixDup);
  if (nGlbNodes < 0) return false;

  if (myProblem &&
      (myProblem->getIntegrandType() & IntegrandBase::PATCH_INTERFACES))
    if (!this->addInterfaceElms())
      return false;

  // Perform specialized preprocessing before the assembly initialization.
  // This typically involves the system-level Lagrange multipliers, etc.
  ASMbase::resetNumbering(nGlbNodes); // to account for possibly added nodes
  if (!this->preprocessBeforeAsmInit(nGlbNodes))
    return false;

  IFEM::cout <<"\nResolving Dirichlet boundary conditions"<< std::endl;

  // Process the Dirichlet boundary conditions in the order of increasing
  // dimension, such that vertex definitions override definitions on edges,
  // and edge definitions override definitions on faces
  size_t nprop = 0;
  int code, dofs, ierr = 0, iwar = 0;
  for (unsigned char dim = 0; nprop < myProps.size(); dim++)
    for (const Property& p : myProps)
      if (abs(p.ldim)%4 == dim)
      {
        nprop++;
        code = p.pindx;
        dofs = abs(code%1000000);
        bool overrideDirichlet = false;
        switch (p.pcode) {
        case Property::DIRICHLET:
          code = 0;
        case Property::DIRICHLET_INHOM:
          break;
        case Property::DIRICHLET_OVERRIDE:
          overrideDirichlet = true;
          break;

        case Property::UNDEFINED:
          ++iwar;
#ifdef SP_DEBUG
          std::cout <<"  ** SIMbase::preprocess: Undefined property set, code="
                    << p.pindx <<" Patch="<< p.patch <<" Item="
                    << (int)p.lindx <<" "<< (int)p.ldim <<"D"<< std::endl;
#endif
        default:
          dofs = 0;
          break;
        }

        if (dofs > 0)
        {
          // A negated basis index marks a normal-direction condition, see
          // SIMinput::setPropertyType. The basis it resolved to is the one
          // carrying the normal component, and the patch is told that the
          // prescribed value for this code lives in the physical frame.
          char pbasis = p.basis;
          if (pbasis < 0)
          {
            pbasis = -pbasis;
            myModel[p.patch-1]->addPiolaDirichlet(code);
          }
          if (this->addConstraint(p.patch,p.lindx,p.ldim,dofs,code,nGlbNodes,
                                  pbasis,overrideDirichlet,p.closure))
            IFEM::cout << std::endl;
          else
            ++ierr;
        }
      }

  if (iwar > 0)
    IFEM::cout <<"\n  ** SIMbase::preprocess: Warning: "<< iwar
               <<" undefined property sets were detected.\n";
  if (ierr > 0)
    std::cerr <<"\n *** SIMbase::preprocess: Error: "<< ierr
              <<" invalid Dirichlet properties were detected.\n"
              <<"     Please check your model, execution aborts..."
              << std::endl;
  else if (iwar > 0)
    IFEM::cout <<"     Please verify your model, execution continues..."
               << std::endl;

  // Compute the set of all MPCs over the whole model. This will also merge
  // multiple constraint equations defined on interfaces between patches.
  MPCSet allMPCs;
  int mpcOk = ASMbase::mergeAndGetAllMPCs(myModel,allMPCs) ? 1 : 0;
#if defined(HAS_PETSC) || defined(HAVE_MPI)
  // The constraints a process is given are those of the patches it owns, so
  // one of them may fail where the others do not. They have to give up
  // together, or the rest hang in the collectives further down.
  if (adm.isParallel())
    mpcOk = adm.allReduce(mpcOk,MPI_MIN);
#endif
  if (!mpcOk)
    return false;

  // Compute coupling coefficients for C1-continuity constraints, if any
  for (ASMbase* pch : myModel)
    if (!pch->initConstraints())
      return false;

  // Set the inhomogeneous dirichlet conditions, in stationary case
  bool timeDependent = this->hasTimeDependentDirichlet();
  if (!timeDependent && !this->initDirichlet())
    return false;

  // Resolve possibly chaining of the MPC equations
  if (!allMPCs.empty())
    ASMbase::resolveMPCchains(allMPCs,myModel,timeDependent);

  // Set initial values for the inhomogeneous dirichlet conditions, if any
  if (timeDependent && !this->initDirichlet(time0))
    return false;

  // Preprocess the result points
  this->preprocessResultPoints();

  // Check if the integrand is monolithic with different nodal DOF types
  std::vector<char> dofTypes;
  if (myProblem)
    myProblem->getNodalDofTypes(dofTypes);

  // Initialize data structures for the algebraic system
  delete mySam;
#ifdef HAS_PETSC
  if (opt.solver == LinAlg::PETSC)
    mySam = new SAMpatchPETSc(*g2l,adm);
  else
    mySam = new SAMpatch();
#else
  mySam = new SAMpatch();
#endif

  if (!static_cast<SAMpatch*>(mySam)->init(myModel,nGlbNodes,dofTypes))
  {
#ifdef SP_DEBUG
    for (ASMbase* pch : myModel)
      pch->printElements(std::cout);
#endif
    return false;
  }

  // Generate element groups for multi-threading
  bool silence = msgLevel < 1 || (msgLevel < 3 && nGlPatches > 1);
  if (opt.validateGroups) silence = false;
  for (ASMbase* pch : myModel)
    if (!pch->empty())
      pch->generateThreadGroups(*myProblem,silence,lagMTOK);

  for (const Property& p : myProps)
    if (p.pcode >= Property::NEUMANN && p.pcode <= Property::ROBIN)
      if (ASMbase* pch = this->getPatch(p.patch); pch && !pch->empty())
        if (abs(p.ldim)+1 == pch->getNoParamDim())
          pch->generateThreadGroups(p.lindx%10,silence,lagMTOK);

  if (opt.validateGroups)
    for (ASMbase* pch : myModel)
      if (!pch->empty() && !pch->validateThreadGroups(mySam))
        return false;

  if (mdFlag > 0)
    nDofS = mySam->getNoDOFs();
  else if (!adm.dd.setup(adm,*this))
  {
    std::cerr <<"\n *** SIMbase::preprocess(): Failed to establish "
              <<" domain decomposition data."<< std::endl;
    return false;
  }

  // Now perform the sub-class specific final preprocessing, if any
  return this->preprocessB() && ierr == 0;
}


/*!
  This method only deals with constraints assigned directly to some (or all)
  FE nodes of the specified patch. The method needs to be overridden by
  the dimension-specific sub-classes to handle constraints on other
  topological entities, such as boundary edges and faces.
*/

bool SIMbase::addConstraint (int patch, int lndx, int ldim, int dirs, int code,
                             int& ngnod, char basis, bool ovrD, char)
{
  if (patch < 1 || patch > static_cast<int>(myModel.size()))
  {
    std::cerr <<" *** SIMbase::addConstraint: Invalid patch index ("<< patch
              <<")."<< std::endl;
    return false;
  }

  const int numdim = this->getNoParamDim();
  const bool doProject = lndx < -10;
  if (doProject) lndx += 10;
  if (lndx < 0 && numdim == 3 && ldim > 3)
    ldim = 2; // local tangent direction is indicated

  IFEM::cout <<"\tConstraining P"<< patch;
  if (ldim >= 0 && ldim < numdim)
    IFEM::cout << (ldim == 0 ? " V" : (ldim == 1 ? " E" : " F")) << abs(lndx);
  IFEM::cout <<" in direction(s) "<< dirs;
  if (lndx < 0)  IFEM::cout << (doProject ? " (local projected)" : " (local)");
  if (code != 0) IFEM::cout <<" code = "<< abs(code);
  if (basis > 1) IFEM::cout <<" basis = "<< static_cast<int>(basis);
#if SP_DEBUG > 1
  std::cout << std::endl;
#endif

  if (ldim == numdim) // Constrain the whole patch (all control/nodal points)
    myModel[patch-1]->constrainPatch(dirs,code);
  else if (ldim == 4) // Explicit nodal constraints
    myModel[patch-1]->constrainNodes(myModel[patch-1]->getNodeSet(lndx),
                                     dirs,code,ovrD);
  else
    return false;

  return true;
}


bool SIMbase::merge (SIMbase* that, const std::map<int,int>* old2new, int poff)
{
  if (this == that)
    return true;
  else if (!mySam || this->mdFlag > 1 || that->mdFlag < 2)
  {
    std::cerr <<" *** SIMbase::merge: Logic error, this->mdFlag = "
              << (short int)this->mdFlag <<" that->mdFlag = "
              << (short int)that->mdFlag << std::endl;
    return false;
  }

  for (ASMbase* pch : that->myModel)
    pch->idx += poff;

  that->shiftGlobalNums(mySam->getNoNodes(),mySam->getNoElms());
  if (!mySam->merge(that->mySam,old2new))
    return false;

  delete that->mySam;
  that->mySam = this->mySam;

  // Set up domain decomposition data when we have merged all models
  if (that->mdFlag == 3 && !adm.dd.setup(adm,*this))
  {
    std::cerr <<"\n *** SIMbase::merge(): Failed to establish "
              <<" domain decomposition data."<< std::endl;
    return false;
  }

  return true;
}


/*!
  This method renumbers the nodes to account for overlapping nodes
  for multi-patch models, duplicated nodes, erased patches, etc.
  In parallel simulations, the resulting mapping \ref myGlb2Loc will map
  the global node numbers to local node numbers on the current processor.
  In serial simulations, this mapping will be unity unless the original global
  node number sequence had "holes" due to duplicated nodes or erased patches.
*/

int SIMbase::renumberNodes (bool renumMNPC)
{
  int ngnod = 0;
  int renum = 0;
  if (preserveNOrder)
  {
    renum = ASMbase::renumberNodes(myModel,myGlb2Loc);
    ngnod = g2l->size();
  }
  else for (ASMbase* pch : myModel)
    renum += pch->renumberNodes(myGlb2Loc,ngnod);

  if (renum > 0)
    IFEM::cout <<"\nRenumbered "<< renum <<" nodes."<< std::endl;

  // Compute the inverse node number mapping (new-to-old)
  myLoc2Glb.resize(ngnod,0);
  for (const std::pair<const int,int>& o2n : *g2l)
    if (o2n.second > 0 && o2n.second <= ngnod)
      myLoc2Glb[o2n.second-1] = o2n.first;

  // Apply the old-to-new node number mapping to all node tables in the model
  myDegenElm.clear();
  ASMs2DC1::renumberNodes(*g2l);
  bool ok = this->renumberNodes(*g2l);
  for (ASMbase* pch : myModel)
    ok &= pch->renumberNodes(*g2l, myLoc2Glb, renumMNPC ? -1 : 0, &myDegenElm);

  return ok ? ngnod : -ngnod;
}


void SIMbase::generateThreadGroups (const Property& p, bool silence)
{
  ASMbase* pch = this->getPatch(p.patch);
  if (pch && !pch->empty() && abs(p.ldim)+1 == pch->getNoParamDim())
    pch->generateThreadGroups(p.lindx%10,silence,lagMTOK);
}


void SIMbase::changeNumThreads ()
{
  for (ASMbase* pch : myModel)
    if (!pch->empty())
      pch->changeNumThreads();
}


VecFunc* SIMbase::getVecFunc (size_t patch, Property::Type ptype) const
{
  for (PropertyVec::const_iterator p = myProps.begin(); p != myProps.end(); ++p)
    if (p->patch == patch)
      if (p->pcode == ptype || ptype == Property::UNDEFINED)
        if (VecFuncMap::const_iterator it = myVectors.find(p->pindx);
            it != myVectors.end())
          return it->second;

  return nullptr;
}


RealFunc* SIMbase::getSclFunc (int code) const
{
  SclFuncMap::const_iterator it = myScalars.find(code);
  return it == myScalars.end() ? nullptr : it->second;
}


bool SIMbase::initSystem (LinAlg::MatrixType mType,
                          size_t nMats, size_t nVec, size_t nScl, bool withRF)
{
  if (!mySam) return true; // Silently ignore when no algebraic system

#if SP_DEBUG > 2
  std::cout <<"\n\nHere is the SAM data for the simulator \""
            << this->getName() <<"\":";
  mySam->print(std::cout);
  for (ASMbase* pch : myModel)
    if (!pch->empty())
    {
      pch->printNodes(std::cout);
      pch->printElements(std::cout);
    }
  printNodalConnectivity(myModel,std::cout);
#endif

  delete myEqSys;
  myEqSys = new AlgEqSystem(*mySam,&adm);

  // Workaround SuperLU bug for tiny systems
  if (mType == LinAlg::SPARSE && this->getNoElms(true) < 3)
  {
    IFEM::cout <<"  ** System too small for SuperLU, falling back to Dense."
               << std::endl;
    mType = LinAlg::DENSE;
  }

  // Force pre-assembly of sparse matrices if not all elements are active at the
  // start of the simulation to ensure the final sparsity pattern is established
  const bool forcePA = mType == LinAlg::SPARSE && this->hasElementActivator();

  return myEqSys->init(mType, mySolParams, nMats, nVec, nScl,
                       withRF, opt.num_threads_SLU, forcePA);
}


bool SIMbase::initSystem (const SIMbase* that)
{
  if (this == that)
    return false;
  else if (myEqSys || this->mdFlag < 2 || that->mdFlag > 1)
  {
    std::cerr <<" *** SIMbase::initSystem: Logic error, this->mdFlag = "
              << (short int)this->mdFlag <<" that->mdFlag = "
              << (short int)that->mdFlag << std::endl;
    return false;
  }

  this->myEqSys = that->myEqSys;
  return true;
}


void SIMbase::initLHSbuffers ()
{
  if (!myProblem) return;

  PROFILE1("Allocate element cache");

  int nElms = 0;
  for (ASMbase* pch : myModel)
    nElms = std::max(nElms,pch->getMaxElmNo());

  myProblem->initMatrixBuffers(this->getNoElms(true,true),nElms);
}


bool SIMbase::setAssociatedRHS (size_t iMat, size_t iVec)
{
  return myEqSys ? myEqSys->setAssociatedVector(iMat,iVec) : false;
}


bool SIMbase::setMode (int mode, bool needIntegr, bool resetSol)
{
  if (myInts.empty() && (myProblem || needIntegr))
    myInts.emplace(0,myProblem);

  for (IntegrandMap::iterator it = myInts.begin(); it != myInts.end(); ++it)
    if (it->second)
    {
      it->second->setMode((SIM::SolutionMode)mode);
      if (resetSol) it->second->resetSolution();
    }
    else
    {
      std::cerr <<" *** SIMbase::setMode: No integrand yet";
      if (it->first > 0) std::cerr <<", code="<< it->first;
      std::cerr <<"."<< std::endl;
      return false;
    }

  return true;
}


void SIMbase::setIntegrationPrm (unsigned short int i, double prm)
{
  if (!myInts.empty())
    for (IntegrandMap::iterator it = myInts.begin(); it != myInts.end(); ++it)
      it->second->setIntegrationPrm(i,prm);
  else if (myProblem)
    myProblem->setIntegrationPrm(i,prm);
  else
    IFEM::cout <<"  ** SIMbase::setIntegrationPrm: myProblem not set yet."
               << std::endl;
}


void SIMbase::setQuadratureRule (size_t ng, bool redimBuffers, bool printQP)
{
  size_t nInterfaceGP = nIntGP = nBouGP = 0;
  for (ASMbase* pch : myModel)
    if (!pch->empty())
    {
      pch->setGauss(ng);
      // Count the interior integration points
      pch->getNoIntPoints(nIntGP,nInterfaceGP);
    }

  if (!myProblem) return;

  for (PropertyVec::const_iterator p = myProps.begin(); p != myProps.end(); ++p)
    if (p->pcode == Property::NEUMANN && myProblem->hasBoundaryTerms())
    {
      // Account for possibly more than one Neumann property on a boundary
      bool notCounted = true;
      for (PropertyVec::const_iterator q = myProps.begin(); q != p; ++q)
        if (q->patch == p->patch && q->lindx%10 == p->lindx%10 &&
            q->pcode == p->pcode)
          notCounted = false;

      if (notCounted) // Count the boundary integration points
        myModel[p->patch-1]->getNoBouPoints(nBouGP,abs(p->ldim),p->lindx);
    }

  // Let the integrands know how many integration points in total we have
  if (redimBuffers)
    for (IntegrandMap::iterator it = myInts.begin(); it != myInts.end(); ++it)
      it->second->initIntegration(nIntGP,nBouGP);

  if (printQP)
  {
    IFEM::cout <<"Number of quadrature points "<< nIntGP;
    if (nInterfaceGP > 0) IFEM::cout <<" "<< nInterfaceGP;
    if (nBouGP > 0) IFEM::cout <<" "<< nBouGP;
    IFEM::cout << std::endl;
  }
}


bool SIMbase::printProblem () const
{
  if (!myProblem)
    return false;

  IFEM::cout <<"\nProblem definition:"<< std::endl;
  myProblem->printLog();

#if SP_DEBUG > 1
  std::cout <<"\nProperty mapping:\n";
  for (const Property& p : myProps)
  {
    switch (p.pcode) {
    case Property::MATERIAL:
      std::cout <<"MATERIAL        : ";
      break;
    case Property::BODYLOAD:
      std::cout <<"BODYLOAD        : ";
      break;
    case Property::NEUMANN:
      std::cout <<"NEUMANN         : ";
      break;
    case Property::NEUMANN_ANASOL:
      std::cout <<"NEUMANN_ANASOL  : ";
      break;
    case Property::NEUMANN_GENERIC:
      std::cout <<"NEUMANN_GENERIC : ";
      break;
    case Property::ROBIN:
      std::cout <<"ROBIN           : ";
      break;
    case Property::RIGID:
      std::cout <<"RIGID           : ";
      break;
    case Property::DIRICHLET:
      std::cout <<"DIRICHLET       : ";
      break;
    case Property::DIRICHLET_INHOM:
    case Property::DIRICHLET_OVERRIDE:
      std::cout <<"DIRICHLET_INHOM : ";
      break;
    case Property::DIRICHLET_ANASOL:
      std::cout <<"DIRICHLET_ANASOL: ";
      break;
    case Property::OTHER:
      std::cout <<"OTHER           : ";
      break;
    default:
      continue;
    }
    std::cout <<"code="<< p.pindx <<"\tP"<< p.patch
              <<"\ttop. item "<< (int)p.lindx
              <<" "<< (int)p.ldim <<"D"<< std::endl;
  }
#endif
  return true;
}


size_t SIMbase::getNoFields (int basis) const
{
  return myModel.empty() ? 0 : myModel.front()->getNoFields(basis);
}


size_t SIMbase::getNoDOFs (bool subSim) const
{
  return subSim ? nDofS : (mySam ? mySam->getNoDOFs() : 0);
}


size_t SIMbase::getNoNodes (int basis) const
{
  if (mySam)
  {
    if (basis == 1)
      return (mySam->getNoNodes('D') + // Default node type for 1st-basis nodes
              mySam->getNoNodes('X') + // Associate X-nodes with 1st basis
              mySam->getNoNodes('0')); // Associate 0-dof nodes with 1st basis
    else if (basis > 1)
      return mySam->getNoNodes('N'+basis);
    else
      return mySam->getNoNodes();
  }
  else if (myModel.size() == 1)
    return myModel.front()->getNoNodes(basis);
  else if (basis < 1 && nGlbNodes > 0)
    return nGlbNodes;

  std::cerr <<" *** SIMbase::getNoNodes: Number of nodes in a multi-patch model"
            <<" is not known at this point."<< std::endl;
  return 0;
}


size_t SIMbase::getNoElms (bool includeXelms, bool includeZelms) const
{
  if (mySam && includeXelms && !includeZelms)
    return mySam->getNoElms();

  size_t noElms = 0;
  for (ASMbase* pch : myModel)
    noElms += pch->getNoElms(includeZelms,includeXelms);

  return noElms;
}


bool SIMbase::getElmNodes (IntVec& mnpc, int iel) const
{
  if (mySam)
    return mySam->getElmNodes(mnpc,iel);
  else if (myModel.size() != 1)
  {
    std::cerr <<" *** SIMbase::getElmNodes: The nodal point correspondance is"
              <<" unknown at this point in a multi-patch model."<< std::endl;
    return false;
  }

  mnpc = myModel.front()->getElementNodes(iel);
  return !mnpc.empty();
}


size_t SIMbase::getNoSolutions (bool allocated) const
{
  return myProblem ? myProblem->getNoSolutions(allocated) : 0;
}


bool SIMbase::usesPiolaTransform () const
{
  return myProblem && myProblem->getIntegrandType() & Integrand::PIOLA_MAPPING;
}


size_t SIMbase::getNoEquations () const
{
  return mySam ? mySam->getNoEquations() : 0;
}


size_t SIMbase::getNoConstraints () const
{
  return mySam ? mySam->getNoConstraints() : 0;
}


size_t SIMbase::getNoRHS () const
{
  return myEqSys ? myEqSys->getNoRHS() : (this->haveDualSol() ? 2 : 1);
}


unsigned char SIMbase::getNoBasis () const
{
  size_t result = myModel.empty() ? 0 : myModel.front()->getNoBasis();
#ifdef SP_DEBUG
  for (size_t i = 1; i < myModel.size(); i++)
    assert(myModel[i]->getNoBasis() == result);
#endif

  return result;
}


bool SIMbase::hasTimeDependentDirichlet () const
{
  for (ASMbase* pch : myModel)
    if (pch->hasTimeDependentDirichlet(myScalars,myVectors))
      return true;

  return false;
}


bool SIMbase::initDirichlet (double time)
{
  Vector dummy;
  return this->updateDirichlet(time,&dummy);
}


/*!
  This method needs to be invoked in the beginning of each time/load step
  if the problem constains time-dependent in-homogeneous Dirchlet conditions.

  If \a prevSol points to an empty vector, the coefficients of the MPC objects
  representing the in-homogeneous Dirichlet conditions are set to the current
  (updated) value of the SpatialFunction defining the Dirichlet condition
  (used for the initial time step), otherwise they are set to the difference
  between the new values from the function, and the previous value which is
  stored in the provided \a prevSol vector.

  If \a prevSol is null, the Dirichlet coefficients are set to zero.
  This is used when doing equilibrium iterations on a fixed time level.

  \sa ASMbase::updateDirichlet() and SAMpatch::updateConstraintEqs().
*/

bool SIMbase::updateDirichlet (double time, const Vector* prevSol,
                               bool tangent)
{
  if (prevSol)
    for (ASMbase* pch : myModel)
      if (!pch->updateDirichlet(myScalars,myVectors,time,nullptr,tangent))
        return false;

  SAMpatch* pSam = dynamic_cast<SAMpatch*>(mySam);
  return pSam ? pSam->updateConstraintEqs(prevSol) : true;
}


bool SIMbase::updateGrid (const RealArray& displ)
{
  if (displ.empty()) return true; // No displacements (yet), totally fine

  for (ASMbase* pch : myModel)
  {
    Vector locdisp;
    if (this->mixedProblem())
      this->extractPatchSolution(displ,locdisp,pch,
                                 pch->getNoSpaceDim(),ASMmxBase::itgBasis);
    else
      pch->extractNodeVec(displ,locdisp,pch->getNoSpaceDim(),-1);

    if (!pch->updateCoords(locdisp))
      return false;
  }

  return true;
}


bool SIMbase::updateGrid (const std::string& field)
{
  if (const RealArray* displ = this->getDependentField(field); displ)
    return this->updateGrid(*displ);

  std::cerr <<" *** SIMbase::updateGrid: No such field \""<< field
            <<"\" registered for \""<< this->getName() <<"\"."<< std::endl;
  return false;
}


/*!
  If \a t1 > \a t0 this method returns \e true only if some elements are
  activated within the time range (\a t0,\a t1]. If \a t1 < \a t0, it returns
  \e true if at least one patch has an element activation function defined.
  If \a t1 equals \a t0, the method always returns \e false.
*/

bool SIMbase::hasElementActivator (double t1, double t0) const
{
  if (std::none_of(myModel.begin(), myModel.end(),
                   [](const ASMbase* p){ return p->getElementActivator(); }))
    return false;
  else if (t1 < t0-1.0e-12)
    return true;
  else if (t1 < t0+1.0e-12)
    return false;

  // Check for newly activated elements
  for (const ASMbase* pch : myModel)
    if (pch->getElementActivator())
      for (size_t iel = 0; iel < pch->getNoElms(true); iel++)
        if (pch->isElementActive(iel,t1) && !pch->isElementActive(iel,t0))
          return true;

  return false;
}


/*!
  The nodes that are connected only to elements that are activated in
  the current (not yet calculated) step, are assigned initial values
  equal to the mean of the other already activated nodes,
  that are connected to the newly activated element.

  If \a stressFree is \e true, the \a solution vector is not updated. Instead,
  the initial coordinates of newly activated control/nodal points are updated
  such that the initial configuration of the newly added elements becomes close
  to stress-free. This may improve the convergence behaviour when activating
  elements in the non-linear simulation with large deformations.
*/

bool SIMbase::updateForNewElements (Vector& solution, const TimeDomain& time,
                                    bool stressFree, int verbose) const
{
  // Find all elements and nodes that were active in the previous time step
  IntSet oldElms, oldNodes;
  for (ASMbase* pch : myModel)
    if (pch->getElementActivator())
      for (size_t iel = 1; iel <= pch->getNoElms(true); iel++)
        if (pch->isElementActive(iel-1,time.t-time.dt))
        {
          oldElms.insert(pch->getElmID(iel));
          for (int inod : pch->getElementNodes(iel))
            oldNodes.insert(pch->getNodeID(1+inod));
        }

  // Find the newly activated elements and assign solution values to
  // the nodes of those elements that were inactive in the previous step
  bool ok = true;
  for (ASMbase* pch : myModel)
    if (pch->getElementActivator())
    {
      RealArray pchSol;
      pch->extractNodeVec(solution,pchSol);
      const size_t nf = pch->getNoFields();
      const size_t nd = pch->getNoSpaceDim();
      Vector newSol(stressFree ? nd*pch->getNoNodes(-1) : 0);
      std::map<int,Vec3> newNodes;
      for (size_t iel = 1; iel <= pch->getNoElms(true); iel++)
        if (pch->isElementActive(iel-1,time.t) &&
            oldElms.find(pch->getElmID(iel)) == oldElms.end())
        {
          // This element is activated in current time step.
          // Find (average) solution of the element nodes
          // which were active in the previous step,
          size_t count = 0;
          Vector oldSol(nf);
          const IntVec& elmNodes = pch->getElementNodes(iel);
          for (int inod : elmNodes)
            if (oldNodes.find(pch->getNodeID(1+inod)) != oldNodes.end())
            {
              if (++count == 1)
                oldSol.fill(pchSol.data()+nf*inod);
              else
                oldSol.add(Vector(pchSol.data()+nf*inod,nf));
              if (verbose > 2)
              {
                IFEM::cout <<"\n\tActive node "<< 1+inod <<" ["
                           << pch->getNodeID(1+inod) <<"]:";
                for (size_t i = 0; i < nf; i++)
                  IFEM::cout <<" "<< pchSol[nf*inod+i];
              }
            }
          if (count > 1)
            oldSol /= static_cast<double>(count);
          if (verbose > 0)
          {
            IFEM::cout <<"\n  Average solution of new active element "
                       << pch->getElmID(iel) <<" in P"<< pch->idx+1 <<" (from "
                       << count <<" of "<< elmNodes.size() <<" nodes):";
            for (double v : oldSol) IFEM::cout <<" "<< v;
          }

          // Assign this solution to the newly activated nodes
          for (int inod : elmNodes)
            if (int nodeId = pch->getNodeID(1+inod);
                oldNodes.find(nodeId) == oldNodes.end())
            {
              std::vector<size_t> indices = pch->getNodeIndices(nodeId);
              for (size_t jnod : indices)
              {
                if (verbose > 0)
                  IFEM::cout <<"\n\tAssigned to new node "<< jnod
                             <<" ["<< nodeId <<"]";
                double* ptr = solution.ptr() + nf*(nodeId-1);
                if (verbose > 1 && !stressFree)
                {
                  IFEM::cout <<" (replacing";
                  for (size_t i = 0; i < nf; i++) IFEM::cout <<" "<< ptr[i];
                  IFEM::cout <<")";
                }
                for (size_t i = 1; i <= nf; i++, ptr++)
                  if (mySam->getEquation(nodeId,i) > 0)
                  {
                    if (stressFree && i <= nd)
                      newSol(nd*jnod-nd+i) = oldSol(i);
                    else
                      *ptr = oldSol(i);
                  }
              }
              if (stressFree)
                newNodes[nodeId] = Vec3(oldSol.ptr(),nd);
            }
          if (verbose > 0)
            IFEM::cout << std::endl;
        }

      if (stressFree)
      {
        // Update initial coordinates such that the start configuration
        // of the new elements is (nearly) stress free
        if (!pch->updateCoords(newSol))
          ok = false;

        // Also update the other not-yet-activated patches using the same nodes
        for (ASMbase* qch : myModel)
          if (qch->inActive(time.t) && qch != pch)
          {
            const size_t nd = qch->getNoSpaceDim();
            newSol.resize(nd*qch->getNoNodes(-1),true);
            for (const std::pair<const int,Vec3>& node : newNodes)
            {
              std::vector<size_t> indices = qch->getNodeIndices(node.first);
              for (size_t inod : indices)
              {
                for (size_t i = 1; i <= nd; i++)
                  newSol(nd*inod-nd+i) = node.second(i);
                if (verbose > 1)
                  IFEM::cout <<"\tAlso updating node "<< inod <<" ["
                             << qch->getNodeID(inod) <<"] in P"<< qch->idx+1
                             <<" with "<< node.second << std::endl;
              }
            }
            if (!qch->updateCoords(newSol))
              ok = false;
          }
      }
    }

  return ok;
}


void SIMbase::getBoundaryNodes (int pcode, IntVec& glbNodes, Vec3Vec* XYZ) const
{
  glbNodes.clear();
  if (XYZ) XYZ->clear();

  for (const Property& prop : myProps)
    if (abs(prop.pindx) == pcode)
    {
      ASMbase* pch = this->getPatch(prop.patch);
      if (!pch) continue; // Silently ignore invalid patch index

      IntVec nodes;
      if (abs(prop.ldim)+1 == pch->getNoParamDim())
        // The boundary is of one dimension lower than the patch
        pch->getBoundaryNodes(abs(prop.lindx%10),nodes);
      else if (abs(prop.ldim)+2 == pch->getNoParamDim())
        // The boundary is of two dimensions lower than the patch
        pch->getBoundary1Nodes(prop.lindx,nodes);
      else if (abs(prop.ldim) == pch->getNoParamDim())
        // The boundary and the patch are of same dimension
        for (size_t node = 1; node <= pch->getNoNodes(); node++)
          glbNodes.push_back(pch->getNodeID(node));
      else if (prop.ldim == 4)
      {
        // The boundary nodes are stored explicitly
        nodes = pch->getNodeSet(prop.lindx);
        for (int& n : nodes) n = pch->getNodeID(n);
      }
      else
        continue; // Silently ignore other/invalid dimension specification

      // Ensure the global node numbers are unique if more than one patch
      for (int nodeId : nodes)
        if (std::find(glbNodes.begin(),glbNodes.end(),nodeId) == glbNodes.end())
        {
          glbNodes.push_back(nodeId);
          if (XYZ)
          {
            size_t inod = pch->getNodeIndex(nodeId,true);
            XYZ->push_back(inod ? pch->getCoord(inod) : Vec3());
          }
        }
    }

#ifdef SP_DEBUG
  std::cout <<"Boundary nodes associated with property code "<< pcode <<":";
  if (glbNodes.empty())
    std::cout <<" (none)";
  else for (size_t i = 0; i < glbNodes.size(); i++)
    std::cout << (i%10 ? " " : "\n") << glbNodes[i];
  std::cout << std::endl;
#endif
}


/*!
  This method extracts the global node numbers of the named set.
  The sets are defined on the patch level, and in case the set
  is defined on more than one patch, the union of the patch-wise
  nodal sets is returned.
*/

IntVec SIMbase::getNodeSet (const std::string& setName) const
{
  IntVec glbNodes;
  for (const ASMbase* pch : myModel)
  {
    const IntVec& nodes = pch->getNodeSet(pch->getNodeSetIdx(setName));
    for (int inod : nodes)
      if (int nodeId = pch->getNodeID(inod);
          std::find(glbNodes.begin(),glbNodes.end(),nodeId) == glbNodes.end())
        glbNodes.push_back(nodeId);
  }

  std::sort(glbNodes.begin(),glbNodes.end());
  return glbNodes;
}


int SIMbase::findClosestNode (const Vec3& X) const
{
  if (myModel.empty()) return -1;

  ASMbase* closestPch = nullptr;
  std::pair<size_t,double> closest(0,1.0e99);
  for (ASMbase* pch : myModel)
    if (std::pair<size_t,double> node = pch->findClosestNode(X);
        node.first > 0 && node.second < closest.second)
    {
      closest = node;
      closestPch = pch;
    }
  if (!closestPch) return -2;

#ifdef SP_DEBUG
  std::cout <<"SIMbase::findClosestNode("<< X <<") -> Node "<< closest.first
            <<" in Patch "<< closestPch->idx+1 <<" distance="<< closest.second
            << std::endl;
#endif

  return closestPch->getNodeID(closest.first);
}


/*!
  This method constitutes the main core of the element assembly process,
  to establish the global linear system of equations to be solved at
  each time/load step (or iteration if nonlinear problem).

  The method loops over all the Integrand objects defining the problem
  to be solved, and for each Integrand it loops over the ASMbase patches
  defining the FE model for doing the numerical integration.
  It also has separate loops for handling the boundary integrals
  (for Neumann and Robin type boundary conditions).
*/

namespace {

/*!
  \brief Maps a point of a patch interface onto the side facing it.
  \param[in] ndim Number of directions the interface has
  \param[in] orient Orientation flag of the interface
  \param[in] a Where along its first direction the point is, as a fraction
  \param[in] b Where along its second, which an edge has none of
  \param[out] c Where that is along the first direction of the other side
  \param[out] d Where along its second

  \details The two sides number the directions of the interface each in their
  own way, and the orientation flag says how. A face has two: its lowest two
  bits reverse each of them and the third says the two sides count them the
  other way round. An edge has one, and the flag says whether the two sides
  run along it in opposite directions.
*/

void facingPoint (int ndim, int orient, double a, double b,
                  double& c, double& d)
{
  if (ndim < 2)
  {
    c = orient ? 1.0-a : a;
    d = 0.0;
    return;
  }

  if (orient & 4)
    std::swap(a,b);

  c = (orient & 2) ? 1.0-a : a;
  d = (orient & 1) ? 1.0-b : b;
}


}


bool SIMbase::gatherInterfaceSolution (IntegrandBase& integrand,
                                        const Vectors& prevSol,
                                        int patch, const IntVec& elms,
                                        std::vector<Vectors>& evec) const
{
  const int lp = this->getLocalPatchIndex(patch);
  ASMbase* pch = myModel[lp-1];

  // The element solutions of one side, read off the vector of its own patch
  if (!this->extractPatchSolution(&integrand,prevSol,lp-1))
    return false;

  std::vector<size_t> nb(pch->getNoBasis());
  for (size_t b = 0; b < nb.size(); b++)
    nb[b] = pch->getNoNodes(1+b);

  evec.resize(elms.size());
  for (size_t e = 0; e < elms.size(); e++)
  {
    const int iel = elms[e]+1;
    const std::vector<size_t> sizes = pch->getElementSizes(iel);
    LocalIntegral* A = integrand.getLocalIntegral(sizes,iel);
    if (!A)
    {
      std::cerr <<" *** SIMbase::gatherInterfaceSolution: No local integral"
                <<" for element "<< iel <<" of patch "<< patch << std::endl;
      return false;
    }

    const bool ok = integrand.initElement(pch->getElementNodes(iel),
                                          sizes,nb,*A);
    if (ok)
      evec[e] = A->vec;
    else
      std::cerr <<" *** SIMbase::gatherInterfaceSolution: Failed to read the"
                <<" solution of element "<< iel <<"\n     of patch "<< patch
                << std::endl;

    A->destruct();
    if (!ok) return false;
  }

  return true;
}


bool SIMbase::assembleInterfaceTerms (IntegrandBase& integrand,
                                       GlobalIntegral& glbInt,
                                       const TimeDomain& time,
                                       const Vectors& prevSol)
{
  if (myIfcElms.empty())
    return true;

  const int piola = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;

  // How many directions an interface of this model has: an edge of a surface
  // has one and a face of a volume has two, and the quadrature over it is of
  // that many
  const int ndim = static_cast<int>(this->getNoParamDim()) - 1;

  const int ng = opt.nGauss[0];
  const double* xg = GaussQuadrature::getCoord(ng);
  const double* wg = GaussQuadrature::getWeight(ng);
  if (!xg || !wg) return false;

  for (const InterfaceElms& ifc : myIfcElms)
  {
    ASMbase* mpch = myModel[ifc.master-1];
    ASMbase* spch = myModel[ifc.slave-1];

    // The solution of an element is gathered from the vector of the patch it
    // belongs to, and there is one of those per patch at a time. So each side
    // of the interface is walked once, as the ordinary elements they are,
    // before the two are put together below.
    std::vector<Vectors> mvec, svec;
    if (!this->gatherInterfaceSolution(integrand,prevSol,ifc.master,
                                       ifc.melms,mvec) ||
        !this->gatherInterfaceSolution(integrand,prevSol,ifc.slave,
                                       ifc.selms,svec))
      return false;

    for (size_t e = 0; e < ifc.melms.size(); e++)
    {
      if (!mpch->isElementInPartition(ifc.melms[e]))
        continue; // this element is in the partition of another process

      const int mel = ifc.melms[e]+1;
      const int sel = ifc.selms[e]+1;
      const int iel = abs(mpch->getElmID(ifc.first+e+1));

      const std::vector<size_t> msizes = mpch->getElementSizes(mel);
      const std::vector<size_t> ssizes = spch->getElementSizes(sel);
      if (msizes.size() != ssizes.size())
      {
        std::cerr <<" *** SIMbase::assembleInterfaceTerms: Patches "
                  << ifc.master <<" and "<< ifc.slave <<" have "
                  << msizes.size() <<" and "<< ssizes.size() <<" bases."
                  << std::endl;
        return false;
      }

      std::vector<size_t> sizes(msizes);
      for (size_t b = 0; b < sizes.size(); b++)
        sizes[b] += ssizes[b];

      LocalIntegral* A = integrand.getLocalIntegral(sizes,iel);
      if (!A)
      {
        std::cerr <<" *** SIMbase::assembleInterfaceTerms: No local integral"
                  <<" for element "<< iel << std::endl;
        return false;
      }

      bool ok = integrand.initElementIfc(mvec[e],svec[e],*A);
      if (!ok)
        std::cerr <<" *** SIMbase::assembleInterfaceTerms: Failed to"
                  <<" initialize element "<< iel << std::endl;

      MxFiniteElement fe1(msizes);
      MxFiniteElement fe2(ssizes);
      Matrix Xnod1, Xnod2, Jac1, Jac2;
      Vec3 n1, n2, X1, X2;
      Vec4 X(nullptr,time.t);

      for (int g = 0; ok && g < (ndim < 2 ? ng : ng*ng); g++)
      {
        const int g1 = g%ng, g2 = g/ng;
        const double a = 0.5*(xg[g1]+1.0);
        const double b = ndim < 2 ? 0.0 : 0.5*(xg[g2]+1.0);
        double c, d;
        facingPoint(ndim,ifc.orient,a,b,c,d);

        if (mpch->evalBoundaryPoint(mel,ifc.midx,a,b,
                                    fe1,Xnod1,Jac1,n1,X1,piola) < 0.0)
        {
          std::cerr <<" *** SIMbase::assembleInterfaceTerms: The mapping of"
                    <<" element "<< mel <<" of patch "<< ifc.master
                    <<"\n     is singular at the interface."<< std::endl;
          ok = false;
          break;
        }

        if (spch->evalBoundaryPoint(sel,ifc.sidx,c,d,
                                    fe2,Xnod2,Jac2,n2,X2,piola) < 0.0)
        {
          std::cerr <<" *** SIMbase::assembleInterfaceTerms: The mapping of"
                    <<" element "<< sel <<" of patch "<< ifc.slave
                    <<"\n     is singular at the interface."<< std::endl;
          ok = false;
          break;
        }

        X.assign(X1);

        if ((X1-X2).length() > 1.0e-8*(1.0+X1.length()))
        {
          std::cerr <<" *** SIMbase::assembleInterfaceTerms: The interface"
                    <<" between patches "<< ifc.master <<" and "<< ifc.slave
                    <<"\n     is paired wrongly: "<< X1 <<" on the one side"
                    <<" faces "<< X2 <<" on the other."<< std::endl;
          ok = false;
          break;
        }

        fe1.h = fe2.h = ndim < 2 ? fe1.detJxW : sqrt(fe1.detJxW);

        fe1.detJxW *= ndim < 2 ? 0.5*wg[g1] : 0.25*wg[g1]*wg[g2];
        fe2.detJxW = fe1.detJxW;

        if (!(ok = integrand.evalBouMx(*A,fe1,fe2,time,X,n1)))
          std::cerr <<" *** SIMbase::assembleInterfaceTerms: The integrand"
                    <<" says it has terms on the patch\n     interfaces but"
                    <<" does not evaluate any."<< std::endl;
      }

      if (ok && !(ok = integrand.finalizeElementIfc(*A)))
        std::cerr <<" *** SIMbase::assembleInterfaceTerms: Failed to"
                  <<" finalize element "<< iel << std::endl;

      if (ok && !(ok = glbInt.assemble(A->ref(),iel)))
        std::cerr <<" *** SIMbase::assembleInterfaceTerms: Failed to"
                  <<" assemble element "<< iel << std::endl;

      A->destruct();
      if (!ok) return false;
    }
  }

  return true;
}


bool SIMbase::assembleSystem (const TimeDomain& time, const Vectors& prevSol,
			      bool newLHSmatrix, bool poorConvg)
{
  PROFILE1("Element assembly");

  // Lambda function for assembling the interior terms for a given patch
  auto assembleInterior = [this,time,&prevSol](IntegrandBase* integrand,
                                               GlobalIntegral& integral,
                                               ASMbase* pch, int pidx)
  {
    if (!integral.haveContributions(pidx,myProps))
      return true;

    if (msgLevel > 1)
      IFEM::cout <<"\nAssembling interior matrix terms for P"<< pch->idx+1
                 << std::endl;

    if (!this->initBodyLoad(pidx))
      return false;

    if (!this->extractPatchSolution(integrand,prevSol,pidx-1))
      return false;

    if (myProblem->getExtractionField())
    {
      if (dualField && dualField->initPatch(pch->idx))
      {
        Matrix extrField(*myProblem->getExtractionField());
        if (!pch->L2projection(extrField,dualField))
          return false;
      }
      else
        myProblem->getExtractionField()->clear();
    }

    integrand->initForPatch(pch);

    if (mySol)
      mySol->initPatch(pch->idx);

#if SP_DEBUG > 2
    integrand->printSolution(std::cout,pch->idx+1);
#endif
    if (!pch->integrate(*integrand,integral,time))
      return false;

    if (!(integrand->getIntegrandType() & IntegrandBase::INTERFACE_TERMS))
      return true;

    ASM::InterfaceChecker* iChk = this->getInterfaceChecker(pch->idx);
    if (!iChk) return true;

    bool ok = pch->integrate(*integrand,integral,time,*iChk);
    delete iChk;
    return ok;
  };

  bool ok = true;
  char initLHS = !newLHSmatrix ? 0 : (fixZeros ? 2 : 1);
  bool isAssembling = (myProblem->getMode() > SIM::INIT &&
                       myProblem->getMode() < SIM::RECOVERY);
  if (isAssembling && myEqSys && mdFlag <= 1)
    myEqSys->initialize(initLHS);

  // Loop over the integrands
  IntegrandMap::const_iterator it;
  for (it = myInts.begin(); it != myInts.end() && ok; ++it)
  {
    if (msgLevel > 1)
      IFEM::cout <<"\n\nProcessing integrand associated with code "<< it->first
                << std::endl;

    GlobalIntegral& sysQ = it->second->getGlobalInt(myEqSys);
    if (&sysQ != myEqSys && isAssembling && mdFlag <= 1)
      sysQ.initialize(initLHS);

    if (isAssembling && mdFlag <= 1)
      it->second->initLHSbuffers(newLHSmatrix);

    if (!prevSol.empty())
      it->second->initIntegration(time,prevSol.front(),poorConvg);

    // Loop over the different material regions, integrating interior
    // coefficient matrix terms for the patch associated with each material
    size_t lp = 0;
    PropertyVec::const_iterator p, p2;
    if (it->second->hasInteriorTerms())
    {
      for (p = myProps.begin(); p != myProps.end() && ok; ++p)
        if (p->pcode == Property::MATERIAL &&
            (it->first == 0 || it->first == p->pindx))
        {
          ASMbase* pch = this->getPatch(p->patch);
          if (!pch)
          {
            std::cerr <<" *** SIMbase::assembleSystem: Patch index "<< p->patch
                      <<" out of range [1,"<< myModel.size() <<"]."<< std::endl;
            ok = false;
          }
          else if (pch->empty())
            continue;
          else if (this->initMaterial(p->pindx))
          {
            if (p->ldim == 5)
              it->second->activateElmGroup(pch->getElementSet(p->lindx));
            else
              it->second->activateElmGroup();
            lp = p->patch;
            ok = assembleInterior(it->second,sysQ,pch,lp);
          }
          else
            ok = false;
        }

      if (lp == 0 && it->first == 0)
        // All patches refer to the same material, and we assume it has been
        // initialized during input processing (thus no initMaterial call here)
        for (lp = 0; lp < myModel.size() && ok; lp++)
          if (!myModel[lp]->empty())
            ok = assembleInterior(it->second,sysQ,myModel[lp],1+lp);
    }

    // Lambda function defining whether boundary contributions exist or not
    auto hasBoundaryTerms = [&integr=it->first,&allInts=myInts]
      (Property::Type pcode, int pindx)
    {
      if (integr == 0) // The main integrand
      {
        if (pcode == Property::NEUMANN)
          return true;
        else if (pcode == Property::ROBIN)
          return allInts.size() == 1;
      }
      else if (integr == pindx) // Additional integrand, weak Dirichlet, etc.
        return pcode == Property::NEUMANN_GENERIC || pcode == Property::ROBIN;
      return false;
    };

    // Assemble contributions from the Neumann boundary conditions
    // and other boundary integrals (Robin properties, contact, etc.)
    it->second->activateElmGroup();
    if (it->second->hasBoundaryTerms())
      for (p = myProps.begin(); p != myProps.end() && ok; ++p)
        if (hasBoundaryTerms(p->pcode,p->pindx))
        {
          ASMbase* pch = this->getPatch(p->patch);
          if (!pch)
          {
            std::cerr <<" *** SIMbase::assembleSystem: Patch index "<< p->patch
                      <<" out of range [1,"<< myModel.size() <<"]."<< std::endl;
            ok = false;
            break;
          }
          else if (pch->empty())
            continue;

          it->second->initForPatch(pch);

          if (mySol)
            mySol->initPatch(pch->idx);

          for (p2 = myProps.begin(); p2 != myProps.end() && ok; ++p2)
            if (p2->pcode == Property::MATERIAL && p->patch == p2->patch)
            {
              ok = this->initMaterial(p2->pindx);
              break;
            }

          if (abs(p->ldim)+1 == pch->getNoParamDim())
          {
            if (p->pcode == Property::NEUMANN_GENERIC ||
                this->initNeumann(p->pindx) ||
                p->pcode == Property::ROBIN)
            {
              if (msgLevel > 1)
                IFEM::cout <<"\nAssembling Neumann matrix terms for boundary "
                           << p->lindx%10 <<" on P"<< pch->idx+1 << std::endl;
              if (p->patch != lp)
                ok &= this->extractPatchSolution(it->second,prevSol,p->patch-1);
              ok &= pch->integrate(*it->second,p->lindx,sysQ,time);
              lp = p->patch;
            }
            else
              ok = false;
          }
          else if (abs(p->ldim) == 1 && pch->getNoParamDim() == 3)
          {
            if (p->pcode == Property::NEUMANN_GENERIC ||
                this->initNeumann(p->pindx) ||
                p->pcode == Property::ROBIN)
            {
              if (msgLevel > 1)
                IFEM::cout <<"\nAssembling Neumann matrix terms for edge "
                           << (int)p->lindx <<" on P"<< pch->idx+1 << std::endl;
              if (p->patch != lp)
                ok &= this->extractPatchSolution(it->second,prevSol,p->patch-1);
              ok &= pch->integrateEdge(*it->second,p->lindx,sysQ,time);
              lp = p->patch;
            }
            else
              ok = false;
          }
        }

    if (ok && (it->second->getIntegrandType() &
               IntegrandBase::PATCH_INTERFACES))
      ok = this->assembleInterfaceTerms(*it->second,sysQ,time,prevSol);

    if (ok) ok = this->assembleDiscreteItems(it->second,time,prevSol);
    if (ok && msgLevel > 1) IFEM::cout <<"\nDone."<< std::endl;
    if (ok && &sysQ != myEqSys && isAssembling && mdFlag%2 == 0)
      ok = sysQ.finalize(newLHSmatrix);
  }
  if (ok && isAssembling && myEqSys && mdFlag%2 == 0)
    ok = myEqSys->finalize(newLHSmatrix);

  if (!ok)
    std::cerr <<" *** SIMbase::assembleSystem: Failure.\n"<< std::endl;

  return ok;
}


bool SIMbase::extractLoadVec (Vector& loadVec, size_t idx, const char* hd) const
{
  if (!myEqSys || !mySam)
    return false;

  // Expand load vector from equation ordering to DOF-ordering
  SystemVector* b = myEqSys->getVector(idx);
  if (!b || !mySam->expandSolution(*b,loadVec,0.0))
    return false;

#if SP_DEBUG > 1
  mySam->printVector(std::cout,loadVec,"\nLoad vector");
#endif
  if (hd)
  {
    Vec3 sumLoad;
    for (int inod = 1; inod <= mySam->getNoNodes(); inod++)
    {
      std::pair<int,int> dofs = mySam->getNodeDOFs(inod);
      int idof = dofs.first-1;
      for (int i = 0; i < 3 && idof < dofs.second; i++, idof++)
        sumLoad[i] += loadVec[idof];
    }
    IFEM::cout <<"\nSum "<< hd <<" : "<< sumLoad << std::endl;
  }

  return true;
}


bool SIMbase::extractScalars (RealArray& values) const
{
  if (!myEqSys) return false;

  values = myEqSys->getScalars();
  for (double v : values)
    if (fabs(v) > utl::zero_print_tol)
      return true;

  return false; // All scalars are zero
}


double SIMbase::extractScalar (size_t idx) const
{
  return myEqSys ? myEqSys->getScalar(idx) : 0.0;
}


bool SIMbase::applyDirichlet (Vector& glbVec) const
{
  return mySam ? mySam->applyDirichlet(glbVec) : false;
}


bool SIMbase::solveEqSystem (Vector& solution, size_t idxRHS, double* rCond,
			     int printSol, bool dumpEqSys, const char* compName)
{
  if (!myEqSys)
  {
    std::cerr <<" *** SIMbase::solveEqSystem: No equation system."<< std::endl;
    return false;
  }

  SystemMatrix* A = myEqSys->getMatrix();
  if (!A || A->isZero())
  {
    std::cerr <<" *** SIMbase::solveEqSystem: All-zero LHS matrix."<< std::endl;
    return false;
  }

  SystemVector* b = myEqSys->getVector(idxRHS);
  if (!b)
  {
    std::cerr <<" *** SIMbase::solveEqSystem: No RHS vector."<< std::endl;
    return false;
  }

  // Dump equation system to file(s) if requested
  if (dumpEqSys)
    this->dumpEqSys(msgLevel > 1);

  // Solve the linear system of equations
  if (msgLevel > 1)
    IFEM::cout <<"\nSolving the equation system ..."<< std::endl;

  double rcn = 1.0;
  utl::profiler->start("Equation solving");
  bool status = A->solve(*b, msgLevel > 1 ? &rcn : rCond);
  utl::profiler->stop("Equation solving");

  if (msgLevel > 1)
  {
    if (rcn < 1.0)
      IFEM::cout <<"\tCondition number: "<< 1.0/rcn << std::endl;
    if (rCond) *rCond = rcn;
  }

  // Dump solution vector to file, if requested
  if (printSol > 0)
  {
    StdVector* sol = dynamic_cast<StdVector*>(b);
    if (sol) this->dumpSolVec(*sol,false);
  }

  // Expand solution vector from equation ordering to DOF-ordering
  if (status && mySam)
    status = mySam->expandSolution(*b, solution, idxRHS == 0 ? 1.0 : 0.0);
  else
    status = false;

  // Sanity check: Ensure that the solution vector is finite
  if (size_t badDof = status ? solution.notFinite() : 0; badDof > 0)
  {
    std::cerr <<" *** SIMbase::solveEqSystem: The solution is not finite,"
              <<" degree of freedom "<< badDof <<" of "<< solution.size()
              <<" is "<< solution[badDof-1] <<"."<< std::endl;
    return false;
  }

#if SP_DEBUG > 2
  printSol = 1000*SP_DEBUG;
#endif
  if (printSol > 0 && status)
    this->printSolutionSummary(solution,printSol,compName);

  return status;
}


bool SIMbase::solveSystem (Vectors& solution, int printSol, const char* cmpName)
{
  size_t nSol = myEqSys ? myEqSys->getNoRHS() : 0;
  if (solution.size() < nSol)
    solution.resize(nSol);

  bool status = nSol > 0;
  for (size_t i = 0; i < nSol && status; i++)
    status = this->solveSystem(solution[i],printSol,nullptr,cmpName,i);

  return status;
}


void SIMbase::printStep (int istep, const TimeDomain& time) const
{
  adm.cout <<"\n  step="<< istep <<"  time="<< time.t << std::endl;
}


void SIMbase::printSolutionSummary (const Vector& solution, int printSol,
                                    const char* compName,
                                    std::streamsize outPrec)
{
  // Compute and print solution norms
  const size_t nf = this->getNoFields(1);
  std::vector<size_t> iMax(nf > 0 ? nf : nsd);
  std::vector<double> dMax(nf > 0 ? nf : nsd);
  double dNorm = this->solutionNorms(solution, dMax.data(), iMax.data(), nf);

  int oldPrec = adm.cout.precision();
  if (outPrec > 0)
    adm.cout << std::setprecision(outPrec);

  if (compName && printSol > 0)
    adm.cout <<"\n >>> Solution summary <<<\n\nL2-norm            : ";
  else if (nf > 1)
    adm.cout <<"  Primary solution summary: L2-norm         : ";
  else
    adm.cout <<"  L2-norm            : ";
  adm.cout << utl::trunc(dNorm);

  std::string solName(compName ? compName : "value");
  if (solName.size() < 15)
    solName.append(15-solName.size(),' ');

  if (nf == 1 && utl::trunc(dMax[0]) != 0.0)
    adm.cout << (compName && printSol > 0 ? "\nMax ": "\n  Max ") << solName
             <<": "<< dMax[0] <<" node "<< iMax[0];
  else if (nf > 1)
    for (size_t d = 0; d < nf; d++)
      if (utl::trunc(dMax[d]) != 0.0)
      {
        char D = (d < 3 ? 'X' : 'u') + d;
        if (compName)
          adm.cout << (printSol > 0 ? "\nMax ": "\n  Max ")
                   << D <<'-'<< solName.substr(0,13) <<": ";
        else
          adm.cout <<"\n                            Max "<< D <<"-component : ";
        adm.cout << dMax[d] <<" node "<< iMax[d];
      }

  adm.cout << std::endl;
  adm.cout << std::setprecision(oldPrec);

  // Print entire solution vector if it is small enough
  if (mySam && mySam->getNoEquations() < printSol)
    mySam->printVector(adm.cout,solution,"Solution vector");
  else // Dump solution vector to file in DOF-order, if requested
    this->dumpSolVec(solution,true,true);
}


void SIMbase::getWorstDofs (const Vector& u, const Vector& r,
                            size_t nWorst, double eps, int iteNorm,
                            std::map<std::pair<int,int>,RealArray>& worst) const
{
  size_t i;
  RealArray data(3);
  std::multimap<double,size_t> energy;

  // Compute the energy at each DOF and insert into a map sorted on the energy
  for (i = 0; i < u.size() && i < r.size(); i++)
    if (iteNorm == 1) // L2-norm of residual
      energy.emplace(fabs(r[i]),i+1);
    else if (iteNorm == 2) // L2-norm of solution correction
      energy.emplace(fabs(u[i]),i+1);
    else // Energy norm
      energy.emplace(fabs(u[i]*r[i]),i+1);

  // Pick the nWorst highest energies from the back of the map
  std::multimap<double,size_t>::reverse_iterator rit = energy.rbegin();
  for (i = 0; i < nWorst && rit != energy.rend(); i++, ++rit)
    if (rit->first > eps)
    {
      data[0] = rit->first;
      data[1] = u(rit->second);
      data[2] = r(rit->second);
      worst[mySam->getNodeAndLocalDof(rit->second)] = data;
    }
}


char SIMbase::getNodeType (int inod) const
{
  return mySam ? mySam->getNodeType(inod) : ' ';
}


Vec4 SIMbase::getNodeCoord (int inod) const
{
  Vec4 Xnod;
  for (ASMbase* pch : myModel)
    if (size_t node = pch->getNodeIndex(inod,true); node > 0)
    {
      Xnod = pch->getCoord(node);
      if (nGlPatches > 1)
        Xnod.idx = pch->idx; // Store patch index, if multi-patch model
      break;
    }

  return Xnod;
}


bool SIMbase::isFixed (int inod, int dof) const
{
  for (ASMbase* pch : myModel)
    if (size_t node = pch->getNodeIndex(inod,true); node > 0)
      return pch->isFixed(node,dof,true);

  return true;
}


int SIMbase::getGlobalNode (int node) const
{
  std::map<int,int>::const_iterator it = utl::findValue(*g2l,node);
  return it != g2l->end() ? it->first : -1;
}


int SIMbase::getLocalNode (int node) const
{
  std::map<int,int>::const_iterator it = g2l->find(node);
  return it != g2l->end() ? it->second : -1;
}


SystemMatrix* SIMbase::getRayleighDampingMatrix (size_t iM, size_t iK) const
{
  SystemMatrix* Cmat = nullptr;
  if (!myEqSys || !myProblem)
    return Cmat;

  const double eps = 1.0e-8;

  double alpha1 = myProblem->getIntegrationPrm(0);
  double alpha2 = myProblem->getIntegrationPrm(1);

  if (alpha2 > eps) // We have stiffness-proportional damping
  {
    Cmat = this->getLHSmatrix(iK,true);
    if (!Cmat)
      std::cerr <<" *** SIMbase::getRayleighDampingMatrix: No stiffness matrix "
                << iK << std::endl;
    else
    {
      Cmat->mult(alpha2);
      if (alpha1 > eps) // We have mass-proportional damping also
      {
        SystemMatrix* Mmat = this->getLHSmatrix(iM,false);
        if (!Mmat)
        {
          std::cerr <<" *** SIMbase::getRayleighDampingMatrix: No mass matrix "
                    << iM << std::endl;
          delete Cmat;
          Cmat = nullptr;
        }
        else if (!Cmat->add(*Mmat,alpha1))
        {
          std::cerr <<" *** SIMbase::getRayleighDampingMatrix: Incompatible"
                    <<" mass- and stiffness matrices"<< std::endl;
          delete Cmat;
          Cmat = nullptr;
        }
      }
    }
  }
  else if (alpha1 > eps) // Only mass-proportional damping
  {
    Cmat = this->getLHSmatrix(iM,true);
    if (!Cmat)
      std::cerr <<" *** SIMbase::getRayleighDampingMatrix: No mass matrix "
                << iM << std::endl;
    else
      Cmat->mult(alpha1);
  }

  return Cmat;
}


SystemMatrix* SIMbase::getLHSmatrix (size_t idx, bool copy) const
{
  if (!myEqSys) return nullptr;

  SystemMatrix* lhs = myEqSys->getMatrix(idx);
  return lhs && copy ? lhs->copy() : lhs;
}


SystemMatrix* SIMbase::releaseLHSmatrix (size_t idx)
{
  return myEqSys ? myEqSys->releaseMatrix(idx) : nullptr;
}


SystemVector* SIMbase::getRHSvector (size_t idx, bool copy) const
{
  if (!myEqSys) return nullptr;

  SystemVector* rhs = myEqSys->getVector(idx);
  return rhs && copy ? rhs->copy() : rhs;
}


void SIMbase::addToRHSvector (size_t idx, const SystemVector& vec, double scale)
{
  if (!myEqSys) return;

  SystemVector* rhs = myEqSys->getVector(idx);
  if (!rhs || scale == 0.0) return;

  rhs->add(vec,scale);
}


void SIMbase::iterationNorms (const Vector& u, const Vector& r,
			      double& eNorm, double& rNorm, double& dNorm) const
{
  eNorm = mySam->dot(r,u,'A');
  rNorm = mySam->norm2(r,'D');
  dNorm = mySam->norm2(u,'D');
}


double SIMbase::solutionNorms (const Vector& x, double* inf,
                               size_t* ind, size_t nf, char type) const
{
  if (inf && ind)
  {
    size_t iabs = 0;
    if (nf == 0)
      nf = nsd;
    else if (nf == static_cast<size_t>(nsd+1) && this->getNoFields(1) == nsd)
      iabs = nf; // flag calculation of max absolute value
    for (size_t d = 1; d <= nf; d++)
    {
      ind[d-1] = d == iabs ? 999 : d;
      inf[d-1] = mySam->normInf(x,ind[d-1],type);
    }
  }

  return mySam->normL2(x,type);
}


NormBase* SIMbase::getNormIntegrand () const
{
  return myProblem->getNormIntegrand(mySol);
}


ForceBase* SIMbase::getBoundaryForceIntegrand (const Vec3* X0) const
{
  return myProblem->getForceIntegrand(X0,mySol);
}


ForceBase* SIMbase::getNodalForceIntegrand () const
{
  return myProblem->getForceIntegrand();
}


/*!
  This method has a similar loop structure as the assembleSystem() method,
  but the resulting integrals are now element norms (and global equivalents)
  instead of a global equation system.

  If an analytical solution is provided, norms of the exact error in the
  solution are also computed. If projected secondary solutions are provided
  (i.e., \a ssol is not empty), norms of the difference between these solutions
   and the directly evaluated secondary solution are computed as well.
*/

bool SIMbase::solutionNorms (const TimeDomain& time,
			     const Vectors& psol, const Vectors& ssol,
			     Vectors& gNorm, Matrix* eNorm, const char* name)
{
  if (!mySam) return true; // Silently ignore when uninitialized system

  PROFILE1("Norm integration");

  size_t nCmp = 0;

  // Lambda function for assembling the interior norm terms for a given patch
  auto assembleNorms = [this,time,psol,&ssol,&nCmp](NormBase* norm,
                                                    GlbNorm& integral,
                                                    ASMbase* pch, int pidx)
  {
    if (!integral.haveContributions(pidx,myProps))
      return true;

    if (!this->extractPatchSolution(psol,pidx-1))
      return false;

    bool ok = true;
    Vector* extrVec = myProblem->getExtractionField();
    if (extrVec && extrFunc.size() == 1)
    {
      if (extrFunc.front()->initPatch(pch->idx))
      {
        Matrix extrField(*extrVec);
        ok = pch->L2projection(extrField,extrFunc.front());
      }
      else
        extrVec->clear();
    }
    else if (extrFunc.size() > 1)
    {
      std::vector<FunctionBase*> activeFunc;
      std::vector<Matrix*>       extrFields;
      activeFunc.reserve(extrFunc.size());
      extrFields.reserve(extrFunc.size());

      for (size_t k = 1; (extrVec = myProblem->getExtractionField(k)); k++)
        if (extrFunc[k-1]->initPatch(pch->idx))
        {
          activeFunc.push_back(extrFunc[k-1]);
          extrFields.push_back(new Matrix(*extrVec));
        }
        else
          extrVec->clear();

      if (!activeFunc.empty())
      {
        ok = pch->L2projection(extrFields,activeFunc);
        for (Matrix* m : extrFields) delete m;
      }
    }

    size_t nfld = myProblem->getNoFields(2);
    size_t nval = pch->getNoProjectionNodes()*nfld;
    for (size_t k = 0; k < ssol.size(); k++)
      if (ssol[k].empty())
        norm->getProjection(k).clear();
      else if (this->fieldProjections())
      {
        Vector c(nval);
        std::copy(ssol[k].begin()+nCmp,ssol[k].begin()+nCmp+nval,c.begin());
        norm->setProjectedFields(pch->getProjectedFields(c,nfld),k);
        nCmp += nval;
      }
      else if (nCmp != pch->getNoFields(1) && pch->getNoFields(2) > 0)
      {
        // Mixed problem using first basis for projection,
        // need a separate MADOF array with nCmp dofs per node
        const IntVec& madof = this->getMADOF(1,nCmp);
        pch->extractNodalVec(ssol[k],norm->getProjection(k),
                             madof.data(),madof.size());
      }
      else
        pch->extractNodeVec(ssol[k],norm->getProjection(k),nCmp,1);

    norm->initForPatch(pch);

    if (mySol)
      mySol->initPatch(pch->idx);

    if (!pch->integrate(*norm,integral,time))
      return false;

    if (!(norm->getIntegrandType() & IntegrandBase::INTERFACE_TERMS))
      return ok;

    ASM::InterfaceChecker* iChk = this->getInterfaceChecker(pch->idx);
    if (!iChk) return ok;

    ok &= pch->integrate(*norm,integral,time,*iChk);
    delete iChk;
    return ok;
  };

  NormBase* norm = myProblem->getNormIntegrand(mySol);
  if (!norm)
  {
#ifdef SP_DEBUG
    std::cout <<"  ** SIMbase::solutionNorms: No integrand."<< std::endl;
#endif
    return true; // Silently ignore when no norm integrand is provided
  }

  if (msgLevel > 1 && name)
    IFEM::cout <<"\nIntegrating solution norms ("<< name <<") ..."<< std::endl;

  myProblem->initIntegration(time,psol.front());
  if (!norm->initIntegration(nIntGP,nBouGP))
    return false;

  norm->initProjection(ssol.size());

  // Number of recovered solution components
  size_t nNodes = this->getNoNodes(1);
  if (nNodes > 0 && !this->fieldProjections())
    for (const Vector& s : ssol)
      if ((nCmp = s.size() / nNodes) > 0)
        break;

#ifdef USE_OPENMP
  // When assembling in parallel, we must always do the norm summation
  // at the end in a serial loop, to avoid that the threads try to update
  // the same memory address simultaneously.
  Matrix dummy;
  if (!eNorm) eNorm = &dummy;
#endif

  // Initialize norm integral classes
  if (!extrFunc.empty())
    gNorm.reserve(norm->getNoFields(0)+1);
  gNorm.resize(norm->getNoFields(0));
  size_t nNorms = 0;
  SIMoptions::ProjectionMap::const_iterator proj_idx = opt.project.begin();
  // count norms if they are:
  // 1) associated with the primary solution
  // 2) associated with a projected secondary solution
  // 3) associated with a residual secondary solution
  // 4) associated with a secondary solution provided through external means
  // 5) associated with an additional group defined in the integrand
  for (size_t i = 0; i < gNorm.size(); i++)
    if (i == 0 || i > ssol.size() || !ssol[i-1].empty() ||
        proj_idx->first == SIMoptions::NONE || norm->hasExternalProjections())
    {
      size_t nNrm = norm->getNoFields(1+i);
      gNorm[i].resize(nNrm,true);
      nNorms += nNrm;
      if (i > 0 && proj_idx != opt.project.end())
        ++proj_idx;
    }

  GlbNorm globalNorm(gNorm,norm->getFinalOperation());
  LintegralVec elementNorms;
  if (eNorm)
  {
    globalNorm.delayAssembly();
    eNorm->resize(nNorms,mySam->getNoElms(),true);
    elementNorms.reserve(eNorm->cols());
    for (size_t c = 0; c < eNorm->cols(); c++)
      elementNorms.push_back(new ElmNorm(eNorm->ptr(c),nNorms));
    norm->setLocalIntegrals(&elementNorms);
  }

  // Loop over the different material regions, integrating solution norm terms
  // for the patch domain associated with each material
  bool ok = true;
  size_t lp = 0;
  ASMbase* pch = nullptr;
  PropertyVec::const_iterator p;
  for (p = myProps.begin(); p != myProps.end() && ok; ++p)
    if (p->pcode == Property::MATERIAL)
      if (!(pch = this->getPatch(p->patch)))
        ok = false;
      else if (pch->empty())
        continue;
      else if (this->initMaterial(p->pindx))
      {
        if (p->ldim == 5)
          norm->activateElmGroup(pch->getElementSet(p->lindx));
        else
          norm->activateElmGroup();
        lp = p->patch;
        ok = assembleNorms(norm,globalNorm,pch,lp);
      }
      else
        ok = false;

  if (lp == 0)
    // All patches are referring to the same material, and we assume it has
    // been initialized during input processing (thus no initMaterial call here)
    for (lp = 0; lp < myModel.size() && ok; lp++)
      if (!myModel[lp]->empty())
        ok = assembleNorms(norm,globalNorm,myModel[lp],1+lp);

  if (norm->hasBoundaryTerms())
    for (p = myProps.begin(); p != myProps.end() && ok; ++p)
      if (p->pcode == Property::NEUMANN)
        if (!(pch = this->getPatch(p->patch)))
          ok = false;
        else if (pch->empty())
          continue;
        else if (abs(p->ldim)+1 == pch->getNoParamDim())
          if (this->initNeumann(p->pindx))
          {
            if (p->patch != lp)
              ok = this->extractPatchSolution(psol,p->patch-1);
            norm->initForPatch(pch);
            if (mySol)
              mySol->initPatch(pch->idx);
            ok &= pch->integrate(*norm,p->lindx,globalNorm,time);
            lp = p->patch;
          }
          else
            ok = false;

        else if (abs(p->ldim)+2 == pch->getNoParamDim())
          if (this->initNeumann(p->pindx))
          {
            if (p->patch != lp)
              ok = this->extractPatchSolution(psol,p->patch-1);
            norm->initForPatch(pch);
            if (mySol)
              mySol->initPatch(pch->idx);
            ok &= pch->integrateEdge(*norm,p->lindx,globalNorm,time);
            lp = p->patch;
          }
          else
            ok = false;

  if (!ok) std::cerr <<" *** SIMbase::solutionNorms: Failure.\n"<< std::endl;

  // Grab element norms calculated on other processes
  if (eNorm && adm.dd.isPartitioned())
    adm.allReduceAsSum(static_cast<RealArray&>(*eNorm));

  // Clean up the dynamically allocated norm objects. This will also perform
  // the actual global norm assembly, in case the element norms are stored,
  // and always when multi-threading is used.
  for (LocalIntegral* elmNorm : elementNorms)
  {
    globalNorm.assemble(elmNorm);
    delete elmNorm;
  }

  // Add problem-dependent external norm contributions
  norm->addBoundaryTerms(gNorm,this->externalEnergy(psol,time));

  if (!extrFunc.empty()) // Make room for extraction function domain volumes
    gNorm.resize(norm->getNoFields(0)+1,Vector(extrFunc.size()));

  delete norm;

  // This gathers results for patches we do not own in case of DD model.
  if (!adm.dd.isPartitioned() || !eNorm)
    for (Vector& glbNorm : gNorm)
      adm.allReduceAsSum(static_cast<RealArray&>(glbNorm));

  return ok && this->postProcessNorms(gNorm,eNorm);
}


double SIMbase::externalEnergy (const Vectors& psol, const TimeDomain&) const
{
  const RealArray* reactionForces = this->getReactionForces();
  if (!reactionForces || !mySam || psol.empty()) return 0.0;

  // Add norm contributions due to inhomogeneous Dirichlet boundary conditions.
  // That is, the path integral of the total solution vector times the
  // reaction forces at the prescribed DOFs.
  if (psol.size() == 1)
    return mySam->normReact(psol.front(),*reactionForces);

  if (prevForces.empty())
    extEnergy += 0.5*mySam->normReact(psol[0]-psol[1],*reactionForces);
  else
    extEnergy += 0.5*mySam->normReact(psol[0]-psol[1],
                                      prevForces.add(*reactionForces));
  prevForces = *reactionForces;

  return extEnergy;
}


/*!
  The content of the output array \a RF is as follows:
  \f[
  RF[0] = \sum_{i=n}^{\rm nnod} \sum_{i=1}^{\rm nsd} f_n^i u_n^i
  \quad\quad\mbox{(energy)}\f]
  \f[
  RF[i] = \sum_{n=1}^{\rm nnod} f_n^i \quad\forall\quad i=1,\ldots,{\rm nsd}
  \f]

  If \a psol representing the displacement field \a u is empty, the first
  norm is omitted and the size of the output array \a RF will be \a nsd.
*/

bool SIMbase::getCurrentReactions (RealArray& RF,
                                   const Vector& psol, int pcode) const
{
  const RealArray* reactionForces = this->getReactionForces();
  if (!reactionForces || !mySam) return false;

  const IntVec* nodes = nullptr;
  IntVec glbNodes;
  if (pcode > 0)
  {
    nodes = &glbNodes;
    this->getBoundaryNodes(pcode,glbNodes);
  }

  RF.clear();
  RF.reserve(psol.empty() ? nsd : 1+nsd);
  if (!psol.empty())
    RF.push_back(mySam->normReact(psol,*reactionForces));
  for (unsigned char dir = 1; dir <= nsd; dir++)
    RF.push_back(mySam->getReaction(dir,*reactionForces,nodes));

#if SP_DEBUG > 1
  if (pcode > 0)
    IFEM::cout <<"\nReaction forces associated with property code "<< pcode;
  else
    IFEM::cout <<"\nHere are the nodal reaction forces:";
  this->printNRforces(glbNodes);
#endif
  return true;
}


bool SIMbase::haveReactions (int pcode) const
{
  IntVec glbNodes;
  if (pcode > 0)
    this->getBoundaryNodes(pcode,glbNodes);

  for (unsigned char dir = 1; dir <= nsd; dir++)
    if (mySam->haveReaction(dir, pcode > 0 ? &glbNodes : nullptr))
      return true;

  return false;
}


const RealArray* SIMbase::getReactionForces () const
{
  return myEqSys ? myEqSys->getReactions() : nullptr;
}


bool SIMbase::systemModes (std::vector<Mode>& solution,
			   int nev, int ncv, int iop, double shift,
			   size_t iA, size_t iB)
{
  if (nev < 1 || ncv <= nev || !myEqSys || !mySam) return false;

  PROFILE1("Eigenvalue analysis");

  Vector eigVal;
  Matrix eigVec;
  if (nev > mySam->getNoEquations()) nev = mySam->getNoEquations();
  if (ncv > mySam->getNoEquations()) ncv = mySam->getNoEquations();

  // Dump equation system to file(s) if requested
  this->dumpEqSys(true);

  // Solve the eigenvalue problem
  IFEM::cout <<"\nSolving the eigenvalue problem ..."<< std::endl;
  SystemMatrix* A = myEqSys->getMatrix(iA);
  SystemMatrix* B = myEqSys->getMatrix(iB);
  bool ok = eig::solve(A,B,eigVal,eigVec,nev,ncv,iop,shift);

  // Expand eigenvectors to DOF-ordering and print out eigenvalues
  bool freq = iop == 3 || iop == 4 || iop == 6 || iop > 10;
  IFEM::cout <<"\n >>> Computed Eigenvalues <<<\n     Mode\t"
             << (freq ? "Frequency [Hz]" : "Eigenvalue");
  solution.resize(nev);
  for (int i = 1; i <= nev && ok; i++)
  {
    solution[i-1].eigNo = i;
    solution[i-1].eqnVec = eigVec.getColumn(i);
    if (!mySam->expandVector(solution[i-1].eqnVec,solution[i-1].eigVec))
      ok = false;
    else if (!freq)
      solution[i-1].eigVal = eigVal(i);
    else if (eigVal(i) < 0.0)
      solution[i-1].eigVal = -sqrt(-eigVal(i))*0.5/M_PI;
    else
      solution[i-1].eigVal =  sqrt( eigVal(i))*0.5/M_PI;

    IFEM::cout <<"\n     "<< i <<"\t\t"<< utl::trunc(solution[i-1].eigVal);
  }
  IFEM::cout << std::endl;
  return ok;
}


bool Mode::orthonormalize (const SystemMatrix& mat)
{
  StdVector tmp;
  if (!mat.multiply(StdVector(eqnVec),tmp))
    return false;

  double scale = tmp.dot(eqnVec);
  if (scale < 1.0e-16)
  {
    std::cerr <<" *** Mode::orthonormalize: Mode shape "<< eigNo
              <<" is zero."<< std::endl;
    return false;
  }

  IFEM::cout <<"   * Mode shape "<< eigNo;
  if (fabs(scale-1.0) < 1.0e-16)
    IFEM::cout <<" is already orthonormal."<< std::endl;
  else
  {
    eqnVec /= scale;
    eigVec /= scale;
    IFEM::cout <<": scale = "<< 1.0/scale << std::endl;
  }

  return true;
}


bool Mode::computeDamping (const SystemMatrix& mat)
{
  StdVector tmp;
  if (!mat.multiply(StdVector(eqnVec),tmp))
    return false;

  damping = tmp.dot(eqnVec);
  IFEM::cout <<"   * Mode "<< eigNo <<": damping = "<< damping << std::endl;

  return true;
}


/*!
  If \a updNewPt is \e true and the model uses element activation,
  control point values connected to not-yet activated elements only
  are initialized to the average of the other control points
  connected to the same element, before the projection is performed.
  See extractPatchSolution().
*/

bool SIMbase::project (Matrix& ssol, const Vector& psol,
                       SIMoptions::ProjectionMethod method,
                       const TimeDomain& time, bool updNewPt) const
{
  PROFILE1("Solution projection");

  if (msgLevel > 1)
    IFEM::cout <<"\nProjecting secondary solution ..."<< std::endl;

  ssol.clear();

  const double extrTime = updNewPt ? time.t : 0.0;
  size_t ngNodes = this->fieldProjections() ? 0 : this->getNoNodes(1);
  Vector count(myModel.size() > 1 ? ngNodes : 0);
  Matrix values;

  if (this->fieldProjections())
    // No nodal averaging - full (potentially discontinuous) representation
    for (ASMbase* pch : myModel)
      if (!pch->empty())
        ngNodes += pch->getNoProjectionNodes();

  GlbL2::Guard guard;
  if (method == SIMoptions::DGL2 || method == SIMoptions::CGL2)
  {
    // Set integration scheme for recovery
    // (usually higher than for the main problem)
    const_cast<SIMbase*>(this)->setQuadratureRule(opt.nGauss[1]);
    // Set global solver parameters associated with this simulator
    GlbL2::SolverParams = myGl2Params;
    GlbL2::Adm = &adm;
  }
  else if (method == SIMoptions::CGL2_INT)
  {
    // Reinitialize the integration point buffers within the integrands (if any)
    // Note: We here use the same integration scheme as for the main problem
    const_cast<SIMbase*>(this)->setQuadratureRule(opt.nGauss[0]);
    myProblem->initIntegration(time,psol);
  }

  // Pass current time to the integrand for solution evaluation, if needed.
  // The negative second argument is used to flag that we are going to
  // do numerical integration, possibly using integration point buffers instead
  // of the result evaluation buffers.
  myProblem->initResultPoints(time.t,-1);

  bool printMsg = msgLevel > 1;
  size_t idx = 0, ofs = 0;
  for (ASMbase* pch : myModel)
  {
    LocalSystem::patch = idx++; // Hack: For patch-wise max-value calculation

    if (pch->empty() || pch->inActive(time.t))
      continue; // skip empty or inactive patches

    // Extract the primary solution control point values for this patch
    if (!this->extractPatchSolution(myProblem,{psol},idx-1,extrTime))
      return false;

    // Initialize material properties for this patch in case of multiple regions
    this->setPatchMaterial(idx);

    // Project the secondary solution and retrieve control point values
    bool ok = false;
    switch (method) {
    case SIMoptions::GLOBAL:
      if (printMsg)
        IFEM::cout <<"\tGreville point projection"<< std::endl;
      ok = pch->evalSolution(values,*myProblem);
      break;

    case SIMoptions::DGL2:
      if (printMsg)
        IFEM::cout <<"\tDiscrete global L2-projection"<< std::endl;
      ok = pch->globalL2projection(values,L2ProbIntegrand(*pch,*myProblem));
      break;

    case SIMoptions::CGL2:
      if (printMsg)
        IFEM::cout <<"\tContinuous global L2-projection"<< std::endl;
      ok = pch->globalL2projection(values,L2ProbIntegrand(*pch,*myProblem),true);
      break;

    case SIMoptions::CGL2_INT:
      if (printMsg)
        IFEM::cout <<"\tContinuous global L2-projection"<< std::endl;
      ok = pch->L2projection(values,myProblem,time);
      break;

    case SIMoptions::SCR:
      if (printMsg)
        IFEM::cout <<"\tSuperconvergent recovery"<< std::endl;
      ok = pch->evalSolution(values,*myProblem,nullptr,'S');
      break;

    case SIMoptions::VDSA:
      if (printMsg)
        IFEM::cout <<"\tVariation diminishing projection"<< std::endl;
      ok = pch->evalSolution(values,*myProblem,nullptr,'A');
      break;

    case SIMoptions::QUASI:
      if (printMsg)
        IFEM::cout <<"\tQuasi interpolation"<< std::endl;
      ok = pch->evalSolution(values,*myProblem,nullptr,'L');
      break;

    case SIMoptions::LEASTSQ:
      if (printMsg)
        IFEM::cout <<"\tLeast squares projection"<< std::endl;
      ok = pch->evalSolution(values,*myProblem,nullptr,'W');
      break;

    default:
      std::cerr <<" *** SIMbase::project: Projection method "<< method
                <<" not implemented."<< std::endl;
    }

    if (!ok)
    {
      std::cerr <<" *** SIMbase::project: Failure when projecting patch "
                << pch->idx+1 <<"."<< std::endl;
      return false;
    }

    if (this->fieldProjections())
    {
      // We cannot assume we have a multi-patch numbering for patch projections,
      // so simply append each vector successively here
      if (ssol.empty())
        ssol.resize(myProblem->getNoFields(2),ngNodes);
      ssol.fillBlock(values,1,ofs+1);
      ofs += pch->getNoProjectionNodes();
    }
    else
    {
      size_t nComps = values.rows();
      size_t nNodes = values.cols();
      if (ssol.empty())
        ssol.resize(nComps,ngNodes);

      // Nodal averaging for nodes referred to by two or more patches
      // (these are typically the interface nodes)
      for (size_t n = 1; n <= nNodes; n++)
        if (count.empty())
          ssol.fillColumn(pch->getNodeID(n),values.getColumn(n));
        else
        {
          int inod = pch->getNodeID(n);
          for (size_t j = 1; j <= nComps; j++)
            ssol(j,inod) += values(j,n);
          count(inod) ++;
        }
    }
    printMsg = false;
  }

  // Divide through by count(n) to get the nodal average at the interface nodes
  for (size_t n = 1; n <= count.size(); n++)
    if (count(n) > 1.0)
      for (size_t j = 1; j <= ssol.rows(); j++)
        ssol(j,n) /= count(n);

  return true;
}


bool SIMbase::project (RealArray& values, const FunctionBase* f,
                       int basis, int iField, int nFields,
                       SIMoptions::ProjectionMethod method, double time) const
{
  GlbL2::Guard guard;
  if (method >= SIMoptions::DGL2 && method <= SIMoptions::CGL2_INT)
  {
    // Set global solver parameters associated with this simulator
    GlbL2::SolverParams = myGl2Params;
    GlbL2::Adm = &adm;
  }

  for (ASMbase* pch : myModel)
  {
    if (pch->empty() || pch->inActive(time))
      continue; // skip empty or inactive patches

    bool ok = true;
    Vector loc_values;
    Matrix ftmp(loc_values);

    switch (method) {
    case SIMoptions::GLOBAL:
      // Greville point projection
      ok = pch->evaluate(f,loc_values,basis,time);
      break;

    case SIMoptions::CGL2_INT:
      // Continuous global L2-projection (version 2)
      if (!pch->separateProjectionBasis())
      {
        ok = pch->L2projection(ftmp,const_cast<FunctionBase*>(f),time);
        break;
      }
      // fall back to version 1 if separate projection basis

    case SIMoptions::CGL2:
      // Continuous global L2-projection (version 1)
      if (myModel.size() > 1 && pch->separateProjectionBasis())
      {
        std::cerr <<" *** L2 projection of explicit functions onto a separate"
                  <<" basis is not available for multi-patch models."
                  << std::endl;
        return false;
      }

      ok = pch->globalL2projection(ftmp,L2FuncIntegrand(*pch,*f,time),true);
      if (myModel.size() == 1 && pch->separateProjectionBasis())
      {
        values = loc_values;
        return ok;
      }
      break;

    default:
      std::cerr <<" *** SIMbase::project: Projection method "<< method
                <<" not implemented for functions."<< std::endl;
      return false;
    }

    if (nFields <= static_cast<int>(f->dim()))
      ok &= this->injectPatchSolution(values,loc_values,pch,f->dim(),basis);
    else if (f->dim() > 1)
    {
      std::cerr <<" *** SIMbase::project: Cannot interleave non-scalar function"
                <<" into a multi-dimensional field."<< std::endl;
      return false;
    }
    else if (iField < nFields)
    {
      // Interleave, with the components of the field on a single basis,
      // which may be one of its own, and as packed by the basis of a mixed one
      const unsigned char nndof = pch->getNoBasis() > 1 ? 0 : nFields;
      size_t i, k = iField;
      Vector loc_vector(loc_values.size()*nFields);
      pch->extractNodeVec(values,loc_vector,nndof,basis);
      for (i = 0; i < loc_values.size(); i++, k += nFields)
        loc_vector[k] = loc_values[i];
      ok &= pch->injectNodeVec(loc_vector,values,nndof,basis);
    }
    else
    {
      std::cerr <<" *** SIMbase::project: Field component "<< iField+1
                <<" is out of range [1,"<< nFields <<"]."<< std::endl;
      return false;
    }

    if (!ok)
    {
      std::cerr <<" *** SIMbase::project: Failure when projecting patch "
                << pch->idx+1 <<"."<< std::endl;
      return false;
    }
  }

  return true;
}


/*!
  If \a time &gt; 0 and element activation is used, this method will also
  assign solution values to control/nodal points only connected to inactive
  elements that are connected to other active elements. These values are
  based on the average nodal values of the connected neighbor element.
*/

bool SIMbase::extractPatchSolution (IntegrandBase* problem, const Vectors& sol,
                                    size_t pindx, double time) const
{
  if (!problem || !mySam) return false;

  ASMbase* pch = this->getPatch(pindx+1);
  if (!pch) return false;

  problem->initNodeMap(pch->getGlobalNodeNums());

  Vectors tmpSol;
  if (pch->getElementActivator() && time > 0.0)
  {
    // We need to assign values to the nodes/control points only connected to
    // not-yet activated elements that are connected to at least one node that
    // also is connected to an active element

    // First, find all currently active elements and nodes
    IntSet activeNodes;
    IntVec inactiveElms;
    for (size_t iel = 1; iel <= pch->getNoElms(true); iel++)
      if (pch->isElementActive(iel-1,time))
        for (int inod : pch->getElementNodes(iel))
          activeNodes.insert(pch->getNodeID(1+inod));
      else
        inactiveElms.push_back(iel);

    for (int iel : inactiveElms)
    {
      // Find mean value for inactive elements connected to active elements
      size_t nanod = 0;
      RealArray nodSol;
      Vectors avgSol(problem->getNoSolutions());
      for (int inod : pch->getElementNodes(iel))
        if (activeNodes.find(pch->getNodeID(1+inod)) != activeNodes.end())
        {
          ++nanod;
          for (size_t i = 0; i < avgSol.size(); i++)
            if (i < sol.size() && !sol[i].empty())
            {
              pch->extractNodalVec(sol[i],nodSol,mySam->getMADOF(),-1,1+inod);
              avgSol[i].add(nodSol);
            }
        }

      if (nanod > 0)
      {
        for (Vector& s : avgSol)
          s *= 1.0/static_cast<double>(nanod);

        if (tmpSol.empty())
          tmpSol = sol;

        // Now assign this value to the connected inactive nodes
        for (int inod : pch->getElementNodes(iel))
          if (activeNodes.find(pch->getNodeID(1+inod)) == activeNodes.end())
            for (size_t i = 0; i < avgSol.size(); i++)
              if (!avgSol[i].empty())
                pch->injectNodalVec(avgSol[i],tmpSol[i],mySam->getMADOF(),1+inod);
      }
    }
  }

  const Vectors& psol = tmpSol.empty() ? sol : tmpSol;

  for (size_t i = 0; i < problem->getNoSolutions(); i++)
    if (i < psol.size() && !psol[i].empty())
      pch->extractNodalVec(psol[i],problem->getSolution(i),mySam->getMADOF());
    else
      problem->getSolution(i).clear();

#if SP_DEBUG > 1
  for (size_t i = 0; i < problem->getNoSolutions(); i++)
    std::cout <<"\nSolution vector "<< i+1 <<" for Patch "<< pch->idx+1
              << problem->getSolution(i);
#endif
  return this->extractPatchDependencies(problem,myModel,pindx);
}


bool SIMbase::project (Vector& ssol, const Vector& psol,
                       SIMoptions::ProjectionMethod method, size_t iComp) const
{
  if (iComp > 0)
  {
    Matrix stmp;
    bool ok = this->project(stmp,psol,method);
    ssol = stmp.getRow(iComp);
    return ok;
  }

  Matrix stmp(ssol);
  return this->project(stmp,psol,method);
}


bool SIMbase::projectAnaSol (Vector& ssol,
                             SIMoptions::ProjectionMethod method) const
{
  if (!mySol) return false;

  FunctionBase* f = mySol->getScalarSecSol();
  if (f)
  {
    ssol.resize(f->dim()*this->getNoNodes());
    return this->project(ssol,f,0,0,0,method);
  }

  f = mySol->getVectorSecSol();
  if (f)
  {
    ssol.resize(f->dim()*this->getNoNodes());
    return this->project(ssol,f,0,0,0,method);
  }

  f = mySol->getStressSol();
  if (f)
  {
    ssol.resize(f->dim()*this->getNoNodes());
    return this->project(ssol,f,0,0,0,method);
  }

  return false;
}


size_t SIMbase::extractPatchSolution (const RealArray& sol, RealArray& vec,
                                      const ASMbase* pch, unsigned char nndof,
                                      unsigned char basis) const
{
  if (!pch || sol.empty()) return 0;

  unsigned char ncmp = pch->getNoFields(basis);
  if (basis && nndof > 0 && nndof != ncmp && pch->getNoFields(2) > 0)
  {
    // Mixed problem, and the incoming global vector field has more (or less)
    // components per node than used on this basis for the primary solution.
    // ==> Need to use a separate MADOF array (pre-computed) on this basis.
    const IntVec& madof = this->getMADOF(basis,nndof);
    pch->extractNodalVec(sol,vec,madof.data(),madof.size());
  }
  else if (mySam && (mySam->getNoNodes('X') > 0 || this->getMDflag() > 0))
  {
    // This is a model with extraordinary nodes,
    // and/or with monolithic coupled simulators
    const int* madof = mySam->getMADOF();
    if (nndof > 0 && nndof != ncmp)
    {
      // Construct a separate MADOF array with nndof DOFs per node
      IntVec& MADOF = extraMADOFs[-nndof];
      if (MADOF.empty())
      {
        MADOF.resize(mySam->getNoNodes()+1,0);
        for (const ASMbase* pch : myModel)
          for (size_t inod = 1; inod <= pch->getNoNodes(); inod++)
          {
            int node = pch->getNodeID(inod);
            if (node > 0 && pch->getNodeType(inod) == 'D')
              MADOF[node] = nndof;
          }

        MADOF[0] = 1;
        for (size_t n = 1; n < MADOF.size(); n++)
          MADOF[n] += MADOF[n-1];

      }
      madof = MADOF.data();
    }

    // Excluding the extraordinary DOFs
    pch->extractNodalVec(sol,vec,madof,-2);
  }
  else
    pch->extractNodeVec(sol,vec,nndof,basis);

  return vec.size();
}


bool SIMbase::injectPatchSolution (RealArray& sol, const RealArray& vec,
                                   const ASMbase* pch, unsigned char nndof,
                                   unsigned char basis) const
{
  if (!pch) return false;

  if (basis && nndof != pch->getNoFields(basis) && pch->getNoFields(2) > 0)
    // Need an additional MADOF
    return pch->injectNodalVec(vec,sol,this->getMADOF(basis,nndof),basis);
  else
    return pch->injectNodeVec(vec,sol,nndof,basis);
}


/*!
  The secondary solution is derived from the primary solution,
  which is assumed to be stored within the Integrand object \ref myProblem.
  The solution is evaluated at the Greville points and then projected onto
  the spline basis to obtain the control point values.
*/

bool SIMbase::evalSecondarySolution (Matrix& field, int pindx) const
{
  ASMbase* pch = pindx >= 0 ? this->getPatch(pindx+1) : nullptr;
  if (!pch) return false;

  this->setPatchMaterial(pindx+1);
  return pch->evalSolution(field,*myProblem);
}


bool SIMbase::fieldProjections () const
{
  // Forced for mixed multi-patch models as the nodal averaging
  // in SIMbase::project() fails.
  if (myModel.size() > 1 && myModel[0]->getNoBasis() > 1)
    return true;

  for (const ASMbase* pch : myModel)
    if (pch->separateProjectionBasis())
      return true;

  return false;
}


/*!
  This method is used by the HDF5Writer, to extract patch-level element results
  from a global norm array, together with the associated component name from
  the underlying NormBase object of the integrand. If \a pindx is negative,
  only the component name is extracted and no results data.
*/

bool SIMbase::extractElmRes (const Matrix& glbRes, Vector& elRes,
                             size_t row, int pindx, std::string& name,
                             const char* prefix) const
{
  size_t iField = myProblem->getNoElmFields();
  if (iField > 0 && row <= iField)
    name = myProblem->getEFieldName(row-1); // Element-wise material parameter

  else if (NormBase* norm = myProblem->getNormIntegrand(mySol); norm)
  {
    const size_t normGrp = std::max(norm->getNoFields(0), 1+opt.project.size());
    SIMoptions::ProjectionMap::const_iterator pit = opt.project.end();

    // Find the name of this result norm from the NormBase object.
    // The first norm group uses the name as it is. The other groups assume
    // the corresponding projection method name as prefix. If the prefix
    // argument is specified, it is used as a common prefix for all norm groups.
    bool found = false;
    size_t iGroup = 0, iComp = 0;
    while (!found && ++iGroup <= normGrp)
    {
      if (iGroup == 2)
        pit = opt.project.begin();
      else if (iGroup > 2 && pit != opt.project.end())
        ++pit;

      iComp = 0;
      while (!found && ++iComp <= norm->getNoFields(iGroup))
        found = ++iField == row;
    }

    if (found)
    {
      // Check if the norm has element contributions
      if (iGroup > 1 || !prefix)
        found = norm->hasElementContributions(iGroup,iComp);
      else if (iComp > 2) // hack: dual refinement indicators as norm #2
        found = false;
    }

    if (found)
    {
      const bool project = pit != opt.project.end();
      if (project)
        name = prefix ? std::string(prefix) + " " + pit->second : pit->second;
      name = norm->getName(iGroup, iComp, project ? name.c_str() : prefix);
    }

    delete norm;
    if (!found)
      return false; // No element contribution for this component
  }
  else
    name = "norm_" + std::to_string(row);

  return pindx >= 0 ? this->extractElmRes(glbRes,elRes,row,pindx) : true;
}


bool SIMbase::extractElmRes (const Matrix& glbRes, Vector& elRes,
                             size_t row, int pindx) const
{
  if (row > glbRes.rows()) return false;

  ASMbase* pch = this->getPatch(pindx+1);
  if (!pch) return false;

  pch->getOutputMaster()->extractElmRes(glbRes,elRes,row);
  return true;
}


bool SIMbase::extractElmRes (const Vector& glbRes, Vector& elRes,
                             int pindx) const
{
  ASMbase* pch = this->getPatch(pindx+1);
  if (!pch) return false;

  pch->getOutputMaster()->extractElmRes(glbRes,elRes);
  return true;
}


bool SIMbase::setPatchMaterial (size_t patch) const
{
  for (const Property& p : myProps)
    if (p.pcode == Property::MATERIAL && p.patch == patch)
      return const_cast<SIMbase*>(this)->initMaterial(p.pindx);

  return false;
}


bool SIMbase::addMADOF (unsigned char basis, unsigned char nndof, bool other)
{
  int key = basis*65536 + nndof;
  if (extraMADOFs.find(key) != extraMADOFs.end())
    return false; // This MADOF already calculated

  IntVec& madof = extraMADOFs[key];
  madof.resize(this->getNoNodes()+1,0);
  if (madof.size() < 2) return false;

  int ierr = 0;
  char nType = basis <= 1 ? 'D' : 'P' + basis-2;
  for (const ASMbase* pch : myModel)
    for (size_t inod = 1; inod <= pch->getNoNodes(); inod++)
      if (int node = pch->getNodeID(inod); node > 0)
      {
        int nndofs = 0;
        if (pch->getNodeType(inod) == nType)
          nndofs = nndof;
        else if (other)
          nndofs = pch->getNodalDOFs(inod);
        if (nndofs > 0 && madof[node] == 0)
          madof[node] = nndofs;
        else if (madof[node] != nndofs)
          ierr++;
      }

  madof[0] = 1;
  for (size_t n = 1; n < madof.size(); n++)
    madof[n] += madof[n-1];

  if (ierr == 0)
    return true;

  std::cerr <<" *** SIMbase::addMADOF: Detected "<< ierr <<" nodes with"
            <<" conflicting number of DOFs in adjacent patches."<< std::endl;
  return false;
}


const IntVec& SIMbase::getMADOF (unsigned char basis,
                                 unsigned char nndof) const
{
  int key = basis*65536 + nndof;
  auto it = extraMADOFs.find(key);
  if (it != extraMADOFs.end())
    return it->second;

  static IntVec empty;
  return empty;
}


void SIMbase::registerDependency (const std::string& name, SIMdependency* sim,
                                  short int nvc, unsigned char basis)
{
  this->registerDependency(sim,name,nvc,myModel,
                           this->getMADOF(basis,nvc).data());
}


void SIMbase::dumpEqSys (bool initialBlankLine)
{
  // Dump system matrix to file, if requested
  for (DumpData& dmp : lhsDump)
    if (dmp.doDump())
    {
      if (initialBlankLine) IFEM::cout <<"\n";
      IFEM::cout <<"Dumping system matrix to file "<< dmp.fname << std::endl;
      std::ofstream os(dmp.fname, dmp.count==1 ? std::ios::out : std::ios::app);
      os << std::setprecision(17);
      double old_tol = utl::zero_print_tol;
      utl::zero_print_tol = dmp.eps;
      SystemMatrix* M = myEqSys->getMatrix(0);
      char matName[16];
      if (dmp.step.size() == 1)
        strcpy(matName,"A");
      else
        sprintf(matName,"A%d",dmp.count);
      for (int i = 0; M; M = myEqSys->getMatrix(++i), ++matName[0])
        M->dump(os,dmp.format,matName); // label matrices as A,B,C,...
      utl::zero_print_tol = old_tol;
      initialBlankLine = false;

      // Note: Using the expand flag here to request dump of MEQN
      if (dmp.expand && dmp.count == 1)
      {
        size_t idot = dmp.fname.find_last_of('.');
        std::ofstream osm(dmp.fname.substr(0,idot) + "_MEQN.txt");
        for (int inod = 1; inod <= mySam->getNoNodes(); inod++)
        {
          IntVec mnen;
          mySam->getNodeEqns(mnen,inod);
          for (int ieq : mnen) osm <<" "<< ieq;
          osm <<"\n";
        }
      }
    }

  if (myEqSys->getNoRHS() == 0)
    return;

  // Dump right-hand-side vector(s) to file, if requested
  for (DumpData& dmp : rhsDump)
    if (dmp.doDump())
    {
      if (initialBlankLine) IFEM::cout <<"\n";
      IFEM::cout <<"Dumping RHS vector to file "<< dmp.fname << std::endl;
      std::ofstream os(dmp.fname, dmp.count==1 ? std::ios::out : std::ios::app);
      os << std::setprecision(17);
      double old_tol = utl::zero_print_tol;
      utl::zero_print_tol = dmp.eps;
      SystemVector* c = myEqSys->getVector(0);
      char vecName[16];
      if (dmp.step.size() == 1)
        strcpy(vecName,"b");
      else
        sprintf(vecName,"b%d",dmp.count);
      for (int i = 0; c; c = myEqSys->getVector(++i), ++vecName[0])
        c->dump(os,dmp.format,vecName); // label vectors as b,c,d,...
      utl::zero_print_tol = old_tol;
      initialBlankLine = false;
    }
}


void SIMbase::dumpSolVec (const Vector& x, bool isExpanded, bool expOnly)
{
  // Dump solution vector to file, if requested.
  // Either in equation order, or in the expanded DOF order.
  for (DumpData& dmp : solDump)
    if ((dmp.expand == isExpanded) || (!dmp.expand && isExpanded && !expOnly))
    {
      if (!dmp.doDump()) continue; // No dump requested for current step

      IFEM::cout <<"Dumping solution vector to file "<< dmp.fname << std::endl;
      std::ofstream os(dmp.fname, dmp.count==1 ? std::ios::out : std::ios::app);
      os << std::setprecision(17);
      double old_tol = utl::zero_print_tol;
      utl::zero_print_tol = dmp.eps;

      char vecName[16];
      if (dmp.step.size() == 1)
        strcpy(vecName,"x");
      else
        sprintf(vecName,"x%d",dmp.count);
      if (dmp.expand == isExpanded)
        StdVector::dump(x,vecName,dmp.format,os);
      else if (mySam)
        if (StdVector solVec; mySam->getSolVec(solVec,x))
          StdVector::dump(solVec,vecName,dmp.format,os);

      utl::zero_print_tol = old_tol;
    }
}


bool SIMbase::assembleForces (const Vector& solution, double t0,
                              RealArray* R, Vector* S)
{
  if (!myProblem) return false;

  // Assign secondary integral to the integrand
  myProblem->setSecondaryInt(new ReactionsOnly(mySam,adm,R,S));

  // Temporarily nullify myEqSys such that the secondary integral will be used
  AlgEqSystem* tmpEqSys = myEqSys;
  myEqSys = nullptr;

  // Integrate the reaction and/or interface forces
  bool ok = this->setMode(SIM::RHS_ONLY) && this->assembleSystem(t0,{solution});

  // Release the secondary integral and restore the system matrix pointer
  myProblem->setSecondaryInt();
  myEqSys = tmpEqSys;

  return ok;
}
