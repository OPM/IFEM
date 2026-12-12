// $Id$
//==============================================================================
//!
//! \file ASMbase.C
//!
//! \date Sep 20 2009
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Base class for spline-based finite element (FE) assembly drivers.
//!
//==============================================================================

#include "ASMbase.h"
#include "ASMenums.h"
#include "ASM2D.h"
#include "ASM3D.h"
#include "IFEM.h"
#include "MPC.h"
#include "Tensor.h"
#include "Vec3.h"
#include "Vec3Oper.h"
#include "Functions.h"
#include "Utilities.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <map>
#include <numeric>
#include <set>


//! This quantity is used to scale the characteristic element sizes which are
//! used by residual error estimates, etc., such that they always are in the
//! range [0,1.0]. Applications have to set an appropriate value, when needed.
double ASMbase::modelSize = 1.0;

int ASMbase::dbgElm = 0;
int ASMbase::gEl = 0;
int ASMbase::gNod = 0;
IntMap ASMbase::xNode;
IntVec ASMbase::Empty;


namespace ASM
{
  CachePolicy cachePolicy = PRE_CACHE;
  bool includeNeighbor_L2 = false;
}


namespace
{
  //! \brief Helper function writing error message for non-implemented methods.
  bool Aerror (const char* name)
  {
    std::cerr <<" *** ASMbase::"<< name
              <<": Must be implemented in a sub-class."<< std::endl;
    return false;
  }
}


ASMbase::ASMbase (unsigned char n_p, unsigned char n_s, unsigned char n_f)
  : MLGE(myMLGE), MLGN(myMLGN), MNPC(myMNPC), shareFE(0), myActiveEls(nullptr)
{
  nf = n_f;
  nsd = n_s > 3 ? 3 : n_s;
  ndim = n_p > nsd ? nsd : n_p;
  nLag = 0;
  nGauss = 0;
  nel = nnod = 0;
  idx = 0;
  firstEl = firstIp = 0;
  myElActive = nullptr;
  active = true;
}


ASMbase::ASMbase (const ASMbase& patch, unsigned char n_f)
  : MLGE(patch.MLGE), MLGN(patch.MLGN), MNPC(patch.MNPC), shareFE('F'),
    nodeSets(patch.nodeSets), firstBp(patch.firstBp),
    myLMTypes(patch.myLMTypes), myLMs(patch.myLMs),
    myActiveEls(nullptr), myRmaster(patch.myRmaster)
{
  nf = n_f > 0 ? n_f : patch.nf;
  nsd = patch.nsd;
  ndim = patch.ndim;
  nLag = patch.nLag;
  nGauss = patch.nGauss;
  nel = patch.nel;
  nnod = patch.nnod;
  idx = patch.idx;
  firstEl = patch.firstEl;
  firstIp = patch.firstIp;
  // Note: Properties are _not_ copied
  myElActive = nullptr; // Element activation function is not copied
  active = true;
}


ASMbase::ASMbase (const ASMbase& patch)
  : MLGE(myMLGE), MLGN(myMLGN), MNPC(myMNPC), shareFE('S'),
    BCode(patch.BCode), firstBp(patch.firstBp), myActiveEls(nullptr)
{
  nf = patch.nf;
  nsd = patch.nsd;
  ndim = patch.ndim;
  nGauss = patch.nGauss;
  nel = patch.nel;
  nnod = patch.nnod;
  idx = patch.idx;
  firstEl = patch.firstEl;
  firstIp = patch.firstIp;

  // Only copy the regular part of the FE data, leave out any extraordinaries

  if (patch.MLGE.size() > nel)
    myMLGE.insert(myMLGE.begin(),patch.MLGE.begin(),patch.MLGE.begin()+nel);
  else
    myMLGE = patch.MLGE;

  if (patch.MLGN.size() > nnod)
    myMLGN.insert(myMLGN.begin(),patch.MLGN.begin(),patch.MLGN.begin()+nnod);
  else
    myMLGN = patch.MLGN;

  if (patch.MNPC.size() > nel)
    myMNPC.insert(myMNPC.begin(),patch.MNPC.begin(),patch.MNPC.begin()+nel);
  else
    myMNPC = patch.MNPC;

  // Can not copy pointers as it might cause problems on destruction
  if (!patch.dCode.empty() || !patch.mpcs.empty())
    std::cerr <<"  ** ASMbase copy constructor: The copied patch has"
              <<" multi-point constraints, these are not copied.\n";

  myElActive = nullptr; // Element activation function is not copied
  nLag = 0; // Lagrange multipliers are not copied
  active = true;
}


ASMbase::~ASMbase ()
{
  for (MPC* mpc : mpcs)
    delete mpc;
  delete myElActive;
}


ASMbase* ASMbase::cloneUnShared () const
{
  const ASM2D* patch2 = dynamic_cast<const ASM2D*>(this);
  if (patch2) return patch2->clone();

  const ASM3D* patch3 = dynamic_cast<const ASM3D*>(this);
  if (patch3) return patch3->clone();

  return nullptr;
}


void ASMbase::clear (bool retainGeometry)
{
  if (retainGeometry)
  {
    // Clear all FE structures, including the elements
    myMLGE.clear();
    myMNPC.clear();
    if (shareFE == 'F')
    {
      const_cast<IntVec&>(MLGE).clear();
      const_cast<IntMat&>(MNPC).clear();
    }
  }
  else // Don't erase the elements, but set them to have zero nodes
    for (IntVec& mnpc : myMNPC)
      mnpc.clear();

  // Erase the nodes, boundary conditions and multi-point constraints
  for (MPC* mpc : mpcs)
    delete mpc;

  myLMs.clear();
  myLMTypes.clear();
  myRmaster.clear();

  myMLGN.clear();
  if (shareFE == 'F')
    const_cast<IntVec&>(MLGN).clear();

  BCode.clear();
  dCode.clear();
  mpcs.clear();
  flippedTies.clear();

  MNEC.clear();

  myActiveEls = nullptr;
}


void ASMbase::invertConnectivities ()
{
  std::vector<IntSet> tmp(nnod);
  for (size_t iel = 0; iel < MNPC.size(); iel++)
    for (int inod : MNPC[iel])
      tmp[inod].insert(iel);

  MNEC.swap(tmp);
}


bool ASMbase::addXElms (short int, short int, size_t, IntVec&)
{
  return Aerror("addXElms(short int,short int,size_t,IntVec&)");
}


std::vector<size_t> ASMbase::getElementSizes (int iel) const
{
  if (iel < 1 || iel > static_cast<int>(MNPC.size()))
    return {};

  return { MNPC[iel-1].size() };
}


bool ASMbase::addInterfaceElms (short int item,
                                const std::vector<IntVec>& xnodes,
                                const std::vector<std::vector<size_t>>& xsizes,
                                int& nextId)
{
  IntVec elms;
  this->getBoundaryElms(item,elms,-1,true);
  if (elms.size() != xnodes.size() || elms.size() != xsizes.size())
  {
    std::cerr <<" *** ASMbase::addInterfaceElms: Boundary "<< item <<" has "
              << elms.size() <<" elements and "<< xnodes.size()
              <<" of them were\n     given a neighbour. They have to match."
              << std::endl;
    return false;
  }

  std::map<int,size_t> at;
  for (const IntVec& nodes : xnodes)
    for (int node : nodes)
      if (at.find(node) == at.end())
      {
        size_t inod = this->getNodeIndex(node);
        if (inod < 1)
        {
          myMLGN.push_back(node);
          inod = MLGN.size();
          myBorrowed.insert(inod); // the other side's, and said to be
        }
        at[node] = inod-1;
      }

  for (size_t e = 0; e < elms.size(); e++)
  {
    const std::vector<size_t> mysizes = this->getElementSizes(1+elms[e]);
    const std::vector<size_t>& theirs = xsizes[e];
    if (mysizes.size() != theirs.size())
    {
      std::cerr <<" *** ASMbase::addInterfaceElms: The element facing element "
                << elms[e]+1 <<" has "<< theirs.size() <<" bases and it has "
                << mysizes.size() <<".\n     They have to match."<< std::endl;
      return false;
    }

    const size_t nXn = std::accumulate(theirs.begin(),theirs.end(),0u);
    if (xnodes[e].size() != nXn)
    {
      std::cerr <<" *** ASMbase::addInterfaceElms: The element facing element "
                << elms[e]+1 <<" has "<< xnodes[e].size() <<" nodes,\n     "
                <<"against the "<< nXn <<" its bases add up to."<< std::endl;
      return false;
    }

    const IntVec& mine = MNPC[elms[e]];
    IntVec mnpc;
    mnpc.reserve(mine.size() + nXn);
    size_t mofs = 0, sofs = 0;
    for (size_t b = 0; b < mysizes.size(); b++)
    {
      mnpc.insert(mnpc.end(),mine.begin()+mofs,mine.begin()+mofs+mysizes[b]);
      for (size_t i = 0; i < theirs[b]; i++)
        mnpc.push_back(at[xnodes[e][sofs+i]]);
      mofs += mysizes[b];
      sofs += theirs[b];
    }

    myMNPC.push_back(mnpc);
    myMLGE.push_back(-(++nextId)); // Flag interface element by a negative
  }

  return true;
}


bool ASMbase::getBoundaryElmSize (int lIndex, size_t& n1, size_t& n2) const
{
  IntVec elms;
  this->findBoundaryElms(elms,lIndex,-1);
  n1 = elms.size();
  n2 = 1;

  return n1 > 0;
}


double ASMbase::evalBoundaryPoint (int, short int, double, double,
                                   MxFiniteElement&,
                                   Matrix&, Matrix&, Vec3&, Vec3&, int) const
{
  Aerror("evalBoundaryPoint(int,short int,double,double,MxFiniteElement&,"
         "Matrix&,Matrix&,Vec3&,Vec3&,int)");
  return -1.0;
}


bool ASMbase::addLagrangeMultipliers (size_t iel, const IntVec& mGLag,
                                      unsigned char nnLag)
{
  if (iel > MNPC.size())
  {
    std::cerr <<" *** ASMbase::addLagrangeMultipliers: Element index "<< iel
              <<" is out of range [1,"<< MNPC.size() <<"]."<< std::endl;
    return false;
  }
  else if (shareFE == 'F')
    return false;

  if (nLag == 0 || iel == 0)
    nLag = nnLag;
  else if (nnLag != nLag)
    return false;

  for (int iLag : mGLag)
  {
    size_t node = 1 + utl::findIndex(MLGN,iLag);
    if (node == 0)
    {
      // Add a new Lagrange multiplier node
      myMLGN.push_back(iLag);
      node = myMLGN.size();
    }

    // Update the nodal (1-based) indices of the Lagrange multipliers
    if (myLMs.empty() || node >= *myLMs.begin())
      myLMs.insert(node);
    else
    {
      std::cerr <<" *** ASMbase::addLagrangeMultipliers: Node "<< node
                <<" is out of range ["<< *myLMs.begin() <<","<< *myLMs.rbegin()
                <<"]."<< std::endl;
      return false;
    }

    size_t idxLag = node - *myLMs.begin();
    if (myLMTypes.size() < idxLag+1)
      myLMTypes.resize(idxLag+1,0);

    myLMTypes[idxLag] = iel == 0 ? 'G' : 'L';

    // Extend the element connectivity table
    if (iel > 0)
      myMNPC[iel-1].push_back(node-1);
    else for (IntVec& mnpc : myMNPC)
      mnpc.push_back(node-1);
  }

  return true;
}


bool ASMbase::addGlobalLagrangeMultipliers (const IntVec& mGLag,
                                            unsigned char nnLag)
{
  return this->addLagrangeMultipliers(0,mGLag,nnLag);
}


void ASMbase::resetNumbering (int n)
{
  gEl = 0;
  gNod = n;
  xNode.clear();
}


size_t ASMbase::getNodeIndex (int globalNum, bool) const
{
  return 1 + utl::findIndex(MLGN,globalNum);
}


std::vector<size_t> ASMbase::getNodeIndices (int globalNum) const
{
  std::vector<int> tmp = utl::findIndices(MLGN,globalNum);
  std::vector<size_t> indices(tmp.size());
  for (size_t i = 0; i < tmp.size(); i++)
    if (tmp[i] >= 0) indices[i] = tmp[i]+1;
  return indices;
}


int ASMbase::getNodeID (size_t inod, bool) const
{
  return inod > 0 && --inod < MLGN.size() ? MLGN[inod] : 0;
}


char ASMbase::getLMType (size_t inod) const
{
  std::set<size_t>::const_iterator firstLM = myLMs.begin();
  return this->isLMn(inod) ? myLMTypes[inod-(*firstLM)] : 0;
}


size_t ASMbase::getElmIndex (int globalNum) const
{
  return 1 + utl::findIndex(MLGE,globalNum);
}


int ASMbase::getElmID (size_t iel) const
{
  return iel > 0 && --iel < MLGE.size() ? abs(MLGE[iel]) : 0;
}


const IntVec& ASMbase::getElementNodes (int iel) const
{
  return iel > 0 && --iel < static_cast<int>(MNPC.size()) ? MNPC[iel] : Empty;
}


bool ASMbase::getElementBBox (Vec3& X0, Vec3& X1, int iel) const
{
  X0 =  1.0e99;
  X1 = -1.0e99;
  Matrix Xnod;
  if (!this->getElementCoordinates(Xnod,iel))
    return false;

  for (size_t d = 1; d <= 3; d++)
    if (d > Xnod.rows())
    {
      X0(d) *= -1.0;
      X1(d) *= -1.0;
    }
    else for (size_t i = 1; i <= Xnod.cols(); i++)
    {
      const double x = Xnod(d,i);
      if (X0(d) > x) X0(d) = x;
      if (X1(d) < x) X1(d) = x;
    }

  return true;
}


unsigned char ASMbase::getNodalDOFs (size_t inod) const
{
  if (this->isLMn(inod))
    return nLag;
  else if (this->isRMn(inod))
    return nsd < 3 ? 3 : 6; // Including rotational DOFs
  else
    return nf;
}


char ASMbase::getNodeType (size_t inod) const
{
  return this->isLMn(inod) ? this->getLMType(inod) : (inod > nnod ? 'X' : 'D');
}


size_t ASMbase::getNoNodes (int basis) const
{
  if (basis > 0)
    return nnod;
  else if (basis < 0 && !myLMs.empty())
    return *myLMs.begin() - 1;
  else
    return MLGN.size();
}


size_t ASMbase::getNoElms (bool includeZeroVolElms, bool includeXElms) const
{
  if (includeZeroVolElms)
    return includeXElms ? MLGE.size() : nel;

  return std::accumulate(MLGE.begin(), MLGE.end(), 0u,
                         [&incNeg=includeXElms](size_t n, int iel)
                         { return iel > 0 || (incNeg && iel < 0) ? n+1u : n; });
}


int ASMbase::getMaxElmNo () const
{
  return MLGE.empty() ? 0 : *std::max_element(MLGE.begin(),MLGE.end());
}


void ASMbase::getNoIntPoints (size_t& nPt, size_t& nIPt)
{
  size_t nGp = 1;
  if (nGauss > 0 && nGauss <= 10)
    for (unsigned char d = 0; d < ndim; d++)
      nGp *= nGauss;
  else
  {
    // Use polynomial order to define number of quadrature points
    int ng[3] = { 0, 0, 0 };
    this->getOrder(ng[0],ng[1],ng[2]);
    for (unsigned char d = 0; d < ndim && d < 3; d++)
      if (nGauss > -ng[d])
        nGp *= ng[d] + nGauss%10;
      else
        nGp = 0;
  }

  firstIp = nPt;
  nPt += nel*nGp; // Note: Includes also the 0-span elements

  // Count additional interface quadrature points
  size_t nInterface = MLGE.size() - nel;
  if (nInterface > 0 && nInterface != nel && nGauss > 0 && nGauss <= 10)
    nIPt += nInterface*nGp/nGauss;
}


void ASMbase::getNoBouPoints (size_t& nPt, char ldim, char lindx)
{
  if (ldim+1 == ndim)
    lindx %= 10; // Mask off Neumann order flag

  size_t nGp = 1;
  if (nGauss > 0 && nGauss <= 10)
    for (char d = 0; d < ldim; d++)
      nGp *= nGauss;
  else
  {
    // Use polynomial order to define number of quadrature points
    int ng[3] = { 0, 0, 0 };
    this->getOrder(ng[0],ng[1],ng[2]);
    ng[(lindx-1)/2] = 1;
    for (unsigned char d = 0; d < ndim; d++)
      if (nGauss > -ng[d])
        nGp *= ng[d];
      else if (d != (lindx-1)/2)
        nGp = 0;
  }

  firstBp[lindx] = nPt;

  nPt += this->getNoBoundaryElms(lindx,ldim)*nGp; // Includes 0-span elements
}


void ASMbase::printNodes (std::ostream& os) const
{
  Matrix X;
  this->getNodalCoordinates(X);
  os <<"\n\nNodal coordinates for Patch "<< idx+1;
  for (size_t inod = 1; inod <= X.cols(); inod++)
  {
    os <<'\n'<< std::setw(4) << inod
       << ' '<< std::setw(4) << MLGN[inod-1] <<':';
    for (size_t i = 1; i <= X.rows(); i++)
      os <<' '<< X(i,inod);
  }
  os << std::endl;
}


void ASMbase::printElements (std::ostream& os) const
{
  if (MNPC.empty()) return;

  os <<"\n\nElement connectivities for Patch "<< idx+1;
  for (size_t iel = 0; iel < MLGE.size(); iel++)
  {
    os <<'\n'<< std::setw(4) << iel+1
       << ' '<< std::setw(4) << MLGE[iel] <<':';
    if (iel < MNPC.size())
      for (int node : MNPC[iel]) os <<" "<< node;
  }
  for (size_t ielx = MLGE.size(); ielx < MNPC.size(); ielx++)
  {
    os <<'\n'<< std::setw(4) << ielx+1 <<" ----:";
    for (int node : MNPC[ielx]) os <<" "<< node;
  }
  os << std::endl;
}


namespace {

/*!
  \brief A helper class used by ASMbase::isFixed().
  \details The class is just an unary function that checks whether a DOF object
  matches the fixed status of a given BC object.
*/

class fixed
{
  int myNode; //!< The internal node number to compare with
  int myDofs; //!< The local DOFs to compare with

public:
  //! \brief Constructor initializing the node and local DOF index.
  fixed(int node, int dof) : myNode(node), myDofs(dof) {}
  //! \brief Returns \e true if the DOF has the same fixed status as \a bc.
  bool operator()(const ASMbase::BC& bc)
  {
    if (bc.node == myNode)
      for (int dof = myDofs; dof > 0; dof /= 10)
	switch (dof%10)
	  {
	  case 1: return bc.CX == 0;
	  case 2: return bc.CY == 0;
	  case 3: return bc.CZ == 0;
	  case 4: return bc.RX == 0;
	  case 5: return bc.RY == 0;
	  case 6: return bc.RZ == 0;
	  }
    return false;
  }
};
}


bool ASMbase::isFixed (int node, int dof, bool all) const
{
  BCVec::const_iterator bit = BCode.begin();
  if (dof < 10 || !all)
    bit = std::find_if(BCode.begin(),BCode.end(),fixed(node,dof));
  else for (int d = dof; d > 0 && bit != BCode.end(); d /= 10)
    if (d <= nf)
      bit = std::find_if(BCode.begin(),BCode.end(),fixed(node,d%10));

  return bit != BCode.end();
}


bool ASMbase::addMPC (MPC*& mpc, int code, bool verbose, bool overrideD)
{
  if (!mpc) return true;

  int sdof = mpc->getSlave().dof;
  BCVec::iterator bit = BCode.end();
  if (sdof >= 1 && sdof <= 6)
    bit = std::find_if(BCode.begin(),BCode.end(),
                       fixed(mpc->getSlave().node,sdof));
  if (bit != BCode.end())
  {
    if (!overrideD)
    {
      // Silently ignore MPCs on DOFs that already are marked as FIXED
      delete mpc;
      mpc = nullptr;
      return true;
    }

    // Override the homogeneous Dirichlet condition for this DOF
    if (bit->free(sdof) == 6)
      BCode.erase(bit); // All DOFs in this node are free (or prescribed)
  }

  std::pair<MPCIter,bool> mit = mpcs.insert(mpc);
  if (mit.second)
  {
#if SP_DEBUG > 1
    if (verbose) std::cout <<"Added constraint: "<< *mpc;
#endif
    if (code != 0) dCode[mpc] = code;
    return true;
  }
  else if (overrideD && (*mit.first)->getNoMaster() == 0)
  {
    // Override the existing Dirichlet condition for this DOF
#ifdef SP_DEBUG
    if (verbose)
      std::cout <<"Replacing constraint "<< **mit.first <<" by "<< *mpc;
#endif
    dCode.erase(*mit.first);
    mpcs.erase(mit.first);
    delete *mit.first;
    mpcs.insert(mpc);
    if (code != 0) dCode[mpc] = code;
    return true;
  }

#ifdef SP_DEBUG
  if (verbose) std::cout <<"Ignored constraint (duplicated slave): "<< *mpc;
#endif
  delete mpc;
  mpc = *mit.first; // This DOF is already a slave in another MPC-equation
  return false;
}


int ASMbase::pairedDirection (int lIndex, int nIndex, bool revers, int dir)
{
  const int mine   = (lIndex%10 + 1)/2;
  const int theirs = (nIndex%10 + 1)/2;
  if (dir == mine)
    return (lIndex+nIndex)%2 ? theirs : -theirs;

  return revers ? theirs-3 : 3-theirs;
}


bool ASMbase::sameParametrization (int lIndex, int nIndex, int orient,
                                   int basis, const ASMbase& neighbor) const
{
  Real2DMat mine, theirs;
  if (!this->getParameterDomain(mine) || !neighbor.getParameterDomain(theirs))
    return true; // nothing to measure them by

  const bool flux = this->dofsMeasureFlux(basis);
  double here = 1.0, there = 1.0;
  for (int dir = 1; dir <= static_cast<int>(mine.size()); dir++)
  {
    if (flux ? dir == basis : dir != basis)
      continue;

    const int paired = mine.size() > 2
      ? std::abs(ASMbase::pairedDirection(lIndex,nIndex,orient,dir))
      : std::abs(ASMbase::pairedDirection(lIndex,nIndex,orient != 0,dir));
    if (paired < 1 || paired > static_cast<int>(theirs.size()))
      return false;

    here  *= mine[dir-1].back() - mine[dir-1].front();
    there *= theirs[paired-1].back() - theirs[paired-1].front();
  }

  return std::fabs(here-there) <=
         1.0e-12*std::max(std::fabs(here),std::fabs(there));
}


int ASMbase::pairedDirection (int lIndex, int nIndex, int norient, int dir)
{
  // The parameter each face holds constant
  const int mine   = (lIndex%10 + 1)/2;
  const int theirs = (nIndex%10 + 1)/2;
  if (dir == mine)
    return (lIndex+nIndex)%2 ? theirs : -theirs;

  // The first of the two parameters along our face, and both of theirs,
  // taking them in increasing order
  const int m1 = mine   == 1 ? 2 : 1;
  const int t1 = theirs == 1 ? 2 : 1, t2 = theirs == 3 ? 2 : 3;

  // The left digit of the orientation swaps the two, and the middle and
  // right digits reverse the first and the second of ours
  const bool swapped = norient > 3;
  const int  paired  = dir == m1 ? (swapped ? t2 : t1) : (swapped ? t1 : t2);
  const int  reverse = dir == m1 ? (norient & 2) : (norient & 1);

  return reverse ? -paired : paired;
}


bool ASMbase::add2PC (int slave, int dir, int master, int code, double coeff)
{
  if (dir < 1 || dir > nf) return true;
  if (slave == master) return true;

  MPC* cons = new MPC(slave,dir);
  bool stat = this->addMPC(cons,code);
  if (cons)
  {
    cons->addMaster(master,dir,coeff);
#if SP_DEBUG > 1
    std::cout <<"Added constraint: "<< *cons;
#endif
  }
  return stat;
}


bool ASMbase::add3PC (int slave, int dir, int master1, int master2, int code)
{
  if (master1 == master2)
    return this->add2PC(slave,dir,master1,code);

  if (dir < 1 || dir > nf) return true;

  MPC* cons = new MPC(slave,dir);
  bool stat = this->addMPC(cons,code);
  if (cons)
  {
    if (master1 != slave) cons->addMaster(master1,dir);
    if (master2 != slave) cons->addMaster(master2,dir);
#if SP_DEBUG > 1
    std::cout <<"Added constraint: "<< *cons;
#endif
  }
  return stat;
}


void ASMbase::addLocal2GlobalCpl (int iSlave, int master, const Tensor& Tlg)
{
  // Establish constraint equations relating the global DOFs
  // of the slave node to the local DOFs of the master node.
  // We here assume there are (at least) nsd unknowns per node,
  // and that only the first nsd DOFs are subjected to transformation.
  int fixDirs = 0;
  for (unsigned char d = 1; d <= nf; d++)
    if (MPC* cons = new MPC(MLGN[iSlave],d); this->addMPC(cons) && cons)
    {
      if (d > nsd)
      {
        if (!this->isFixed(master,d))
          cons->addMaster(master,d);
      }
      else for (unsigned char c = 1; c <= nsd; c++)
      {
        if (!this->isFixed(master,c))
          cons->addMaster(master,c,Tlg(d,c));
      }

      if (cons->getNoMaster() == 0)
      {
        // All master DOFs are fixed.
        // Then the MPC-equation is not needed, fix the slave DOF instead.
        mpcs.erase(cons);
        delete cons;
        fixDirs = d + 10*fixDirs;
      }
#if SP_DEBUG > 1
      else
        std::cout <<"Added constraint: "<< *cons;
#endif
    }

  if (fixDirs > 0)
    this->fix(iSlave+1,fixDirs);
}


bool ASMbase::createRgdMasterNode (int& gMaster, const Vec3& Xpt)
{
  bool newNode = gMaster == 0;
  if (newNode)
    gMaster = ++gNod;
  else if (std::find(MLGN.begin()+nnod,MLGN.end(),gMaster) != MLGN.end())
    return newNode; // This node has already been created

#if SP_DEBUG > 1
  std::cout <<"Adding extra-ordinary node "<< gMaster
            <<" for rigid coupling in Patch "<< idx+1 << std::endl;
#endif
  myMLGN.push_back(gMaster);
  myRmaster[myMLGN.size()] = { Xpt.x, Xpt.y, Xpt.z };
  return newNode;
}


void ASMbase::addRigidMPC (int gSlave, int gMaster, const Vec3& dX)
{
  for (unsigned short int dof = 1; dof <= nf; dof++)
    if (MPC* cons = new MPC(gSlave,dof); this->addMPC(cons) && cons)
    {
      // Add one-to-one translation coupling
      cons->addMaster(gMaster,dof,1.0);
      // Add translation-to-rotation coupling
      switch (dof) {
      case 1: // u_x = dZ*theta_y - dY*theta_z
        cons->addMaster(gMaster,5, dX.z);
        cons->addMaster(gMaster,6,-dX.y);
        break;
      case 2: // u_y = dX*theta_z - dZ*theta_x
        cons->addMaster(gMaster,4,-dX.z);
        cons->addMaster(gMaster,6, dX.x);
        break;
      case 3: // u_z = dY*theta_x - dX*theta_y
        cons->addMaster(gMaster,4, dX.y);
        cons->addMaster(gMaster,5,-dX.x);
        break;
      }
#if SP_DEBUG > 1
      std::cout <<"Added constraint: "<< *cons;
#endif
    }
}


bool ASMbase::addRigidCpl (int lindx, int ldim, int basis,
                           int& gMaster, const Vec3& Xmaster, bool extraPt)
{
  if (ldim+1 != ndim)
  {
    IFEM::cout <<"  ** ASMbase::addRigidCpl: Not implemented for "
               << ldim <<"-dimensional boundaries (ignored)."<< std::endl;
    return false;
  }

  if (extraPt) // The master point is not a patch node, create an extra node
    extraPt = this->createRgdMasterNode(gMaster,Xmaster);

  IntVec nodes;
  this->getBoundaryNodes(lindx,nodes,basis,1,0,true);
  this->addRigidCouplings(gMaster,Xmaster,nodes);
  return extraPt;
}


void ASMbase::addRigidCouplings (int gMaster, const Vec3& Xmaster,
                                 const IntVec& slaveNodes)
{
  for (int node : slaveNodes)
  {
    Vec3 dX = this->getCoord(node) - Xmaster;
    if (nsd == 3)
      this->addRigidMPC(MLGN[node-1],gMaster,dX);
    else if (nsd == 2 && nf > 1)
    {
      // Special for 2D problems with (at least) 2 nodal DOFs
      if (MPC* cons = new MPC(MLGN[node-1],1); this->addMPC(cons) && cons)
      {
        cons->addMaster(gMaster,1, 1.0);
        cons->addMaster(gMaster,3,-dX.y);
#if SP_DEBUG > 1
        std::cout <<"Added constraint: "<< *cons;
#endif
      }
      if (MPC* cons = new MPC(MLGN[node-1],2); this->addMPC(cons) && cons)
      {
        cons->addMaster(gMaster,2, 1.0);
        cons->addMaster(gMaster,3, dX.x);
#if SP_DEBUG > 1
        std::cout <<"Added constraint: "<< *cons;
#endif
      }
    }
  }
}


void ASMbase::addNodalCouplings (int slave, const IntVec& masters,
                                 const RealArray& weights)
{
  for (unsigned short int dof = 1; dof <= nf; dof++)
    if (MPC* cons = new MPC(MLGN[slave-1],dof); this->addMPC(cons) && cons)
    {
      for (size_t i = 0; i < masters.size() && i < weights.size(); i++)
        cons->addMaster(MLGN[masters[i]-1],dof,weights[i]);
#if SP_DEBUG > 1
      std::cout <<"Added constraint: "<< *cons;
#endif
    }
}


MPC* ASMbase::findMPC (int node, int dof) const
{
  MPC slave(node,dof);
  MPCIter cit = mpcs.find(&slave);
  return cit == mpcs.end() ? nullptr : *cit;
}


bool ASMbase::addPeriodicity (size_t master, size_t slave, int dir)
{
  int slaveNode  = this->getNodeID(slave);
  int masterNode = this->getNodeID(master);
  if (slaveNode < 1 || masterNode < 1)
  {
    std::cerr <<" *** ASMbase::addPeriodicity: Invalid node indices "
	      << master <<", "<< slave << std::endl;
    return false;
  }

  if (this->add2PC(masterNode,dir,slaveNode) ||
      this->add2PC(slaveNode,dir,masterNode))
    return true;

  std::cerr <<" *** ASMbase::addPeriodicity: Failed to connect nodes "
	    << masterNode <<" and "<< slaveNode <<" in direction "
	    << dir << std::endl;
  return false;
}


bool ASMbase::makePeriodic (size_t master, size_t slave, int dirs)
{
  std::set<int> dofs(utl::getDigits(dirs));
  if (dofs.size() == nf && *dofs.rbegin() == nf)
    // If all DOFs are going to be coupled, assign a common global node number
    return ASMbase::collapseNodes(*this,master,*this,slave);

  bool ok = true;
  for (int dof : dofs)
    ok &= this->addPeriodicity(master,slave,dof);
  return ok;
}


/*!
  If \a xtol is negative, the check for matching nodes is skipped.
*/

bool ASMbase::selfInterconnect (const std::vector<Ipair>& nodes, double xtol)
{
  size_t nonMatching = 0;
  for (const Ipair& np : nodes)
    if (xtol < 0.0 ||
        this->getCoord(np.first).equal(this->getCoord(np.second),xtol))
      ASMbase::collapseNodes(*this,np.first,*this,np.second);
    else if (++nonMatching <= 20)
      std::cerr <<" *** ASMbase::selfInterconnect: Non-matching nodes "
                << np.first <<": "<< this->getCoord(np.first)
                <<"\n                                               and "
                << np.second <<": "<< this->getCoord(np.second) << std::endl;
    else if (nonMatching == 21)
      std::cerr <<"     ..."<< std::endl;

  if (nonMatching > 20)
    std::cerr <<" *** ASMbase::selfInterconnect: A total of "<< nonMatching
              <<" nodes were detected."<< std::endl;

  return nonMatching == 0;
}


void ASMbase::constrainPatch (int dof, int code)
{
  if (code > 0)
    std::cerr <<"  ** ASMbase::constrainPatch: Projection onto the spline basis"
              <<" not yet implemented!"<< std::endl;
  else if (code < 0)
    code = -code;

  for (size_t node = 1; node <= this->getNoNodes(1); node++)
    this->prescribe(node,dof,code);
}


void ASMbase::constrainNodes (const IntVec& nodes, int dof, int code,
                              bool overrideD)
{
  if (code < 0) code = -code;

  int maxNod = this->getNoNodes(1);
  for (int node : nodes)
    if (node > 0 && node <= maxNod)
      this->prescribe(node,dof,code,overrideD);
    else
      std::cerr <<"  ** ASMbase::constrainNodes: Node "<< node
                <<" is out of range [1,"<< maxNod <<"]."<< std::endl;
}


bool ASMbase::constrainXnode (int node, int dof, int code)
{
  for (size_t inod = nnod+1; inod <= MLGN.size(); inod++)
    if (this->isRMn(inod) && MLGN[inod-1] == node)
    {
      this->prescribe(inod,dof,code);
      return true;
    }

  return false;
}


int ASMbase::prescribe (size_t inod, int dirs, int code, bool overrideD)
{
  if (code == 0)
    return this->fix(inod,dirs);

  int node = this->getNodeID(inod);
  if (node < 1 || dirs < 1)
    return dirs;

  int ignoredDirs = 0;
  for (int dof : utl::getDigits(dirs))
    if (dof <= nf)
    {
      MPC* mpc = new MPC(node, dof, code == 0 ? 0.0 : 1.0);
      if (!this->addMPC(mpc,code,true,overrideD))
        ignoredDirs = 10*ignoredDirs + dof;
    }
    else
    {
      ignoredDirs = 10*ignoredDirs + dof;
      std::cerr <<"  ** ASMbase::prescribe: Ignoring invalid DOF code "<< dof
                << std::endl;
    }

  return ignoredDirs;
}


/*!
  \brief Equality operator for BC objects comparing node numbers and DOF codes.
*/

bool operator== (const ASMbase::BC& rhs, const ASMbase::BC& lhs)
{
  return (rhs.node == lhs.node &&
          rhs.CX == lhs.CX && rhs.CY == lhs.CY && rhs.CZ == lhs.CZ &&
          rhs.RX == lhs.RX && rhs.RY == lhs.RY && rhs.RZ == lhs.RZ);
}


/*!
  \brief Equality operator for BC objects comparing node numbers only.
*/

bool operator== (const ASMbase::BC& rhs, const int& lhs)
{
  return rhs.node == lhs;
}


int ASMbase::BC::free (int dof)
{
  switch (dof) {
  case 1: CX = 1; break;
  case 2: CY = 1; break;
  case 3: CZ = 1; break;
  case 4: RX = 1; break;
  case 5: RY = 1; break;
  case 6: RZ = 1; break;
  }

  return (CX + CY + CZ + RX + RY + RZ);
}


int ASMbase::BC::fix (int dof)
{
  switch (dof) {
  case 1: CX = 0; break;
  case 2: CY = 0; break;
  case 3: CZ = 0; break;
  case 4: RX = 0; break;
  case 5: RY = 0; break;
  case 6: RZ = 0; break;
  }

  return 6 - (CX + CY + CZ + RX + RY + RZ);
}


int ASMbase::fix (size_t inod, int dirs)
{
  int node = this->getNodeID(inod);
  if (node < 1 || dirs < 1)
    return dirs;

  BCVec::iterator bit = std::find(BCode.begin(),BCode.end(),node);
  if (bit == BCode.end())
  {
    BCode.push_back(BC(node));
    bit = BCode.end()-1;
  }

#if SP_DEBUG > 1
  BC old = *bit;
#endif

  int invalidDOFs = 0;
  for (int dof : utl::getDigits(dirs))
    if (dof <= nf)
      bit->fix(dof);
    else
    {
      invalidDOFs = 10*invalidDOFs + dof;
      std::cerr <<"  ** ASMbase::fix: Ignoring invalid DOF code "<< dof
                << std::endl;
    }

#if SP_DEBUG > 1
  if (!(old == *bit))
    std::cout <<"\tFixed node: "<< node <<" "<< dirs << std::endl;
#endif
  return invalidDOFs;
}


bool ASMbase::holdAtZero (size_t inod, int dof, bool commit)
{
  const int node = this->getNodeID(inod);
  if (node < 1 || dof < 1 || dof > this->getNodalDOFs(inod))
    return false; // not a component of a node of this patch at all

  if (dof <= 6 && dof <= nf)
    return commit ? this->fix(inod,dof) == 0 : true;

  // An equation on the component already, which will do if it is this one:
  // no masters, no constant, and no function to give it one later
  if (MPC* held = this->findMPC(node,dof))
    return held->getNoMaster() == 0 && held->getSlave().coeff == 0.0 &&
           dCode.find(held) == dCode.end();
  else if (!commit)
    return true;

  // A fixed slave takes the equation, and says the component is held already
  MPC* zero = new MPC(node,dof);
  return this->addMPC(zero);
}


bool ASMbase::allDofs (int dirs) const
{
  int myDof = 0;
  for (int dof : utl::getDigits(dirs))
    if (++myDof != dof)
      return false;

  return myDof == nf;
}


bool ASMbase::resolveFlippedTies (const ASM::PatchVec& model)
{
  std::map<int,std::pair<int,double>> parent;
  std::function<std::pair<int,double>(int)> root =
    [&parent,&root](int node) -> std::pair<int,double>
  {
    auto it = parent.find(node);
    if (it == parent.end() || it->second.first == node)
      return { node, 1.0 };

    const std::pair<int,double> r = root(it->second.first);
    it->second = { r.first, r.second*it->second.second };
    return it->second;
  };

  std::set<int> nodes, vanish;
  for (ASMbase* pch : model)
    for (const FlippedTie& tie : pch->flippedTies)
    {
      const int slave = pch->getNodeID(tie.inod);
      const int master = tie.master ? tie.master->getNodeID(tie.jnod) : 0;
      if (slave < 1 || master < 1)
        continue;

      nodes.insert(slave);
      nodes.insert(master);
      const std::pair<int,double> rs = root(slave);
      const std::pair<int,double> rm = root(master);
      if (rs.first != rm.first)
      {
        parent[rs.first] = { rm.first, -rm.second/rs.second };
        if (vanish.erase(rs.first) > 0)
          vanish.insert(rm.first);
      }
      else if (std::fabs(rs.second + rm.second) > 1.0e-12)
        vanish.insert(rs.first); // the two ways round the loop disagree
    }

  auto&& resolved = [&model](bool done)
  {
    if (done)
      for (ASMbase* pch : model)
        pch->flippedTies.clear();

    return done;
  };

  if (nodes.empty())
    return resolved(true); // nothing was tied, nothing to look up either

  std::map<int,std::pair<ASMbase*,size_t>> owner;
  for (ASMbase* pch : model)
    for (size_t inod = 1; inod <= pch->MLGN.size(); inod++)
      owner.emplace(pch->MLGN[inod-1],std::make_pair(pch,inod));

  auto&& constrain = [&owner](int node) -> std::pair<ASMbase*,size_t>
  {
    std::map<int,std::pair<ASMbase*,size_t>>::const_iterator it =
      owner.find(node);
    return it == owner.end() ? std::pair<ASMbase*,size_t>(nullptr,0)
                             : it->second;
  };

  using DOFkey = std::pair<int,int>;

  std::set<DOFkey> fixedDofs;
  for (ASMbase* pch : model)
    for (BCVec::const_iterator bit = pch->begin_BC();
         bit != pch->end_BC(); ++bit)
    {
      const char code[6] = { bit->CX, bit->CY, bit->CZ,
                             bit->RX, bit->RY, bit->RZ };
      for (int dof = 1; dof <= 6; dof++)
        if (code[dof-1] == 0)
          fixedDofs.insert({bit->node,dof});
    }

  std::map<DOFkey,std::pair<ASMbase*,MPC*>> equations;
  for (ASMbase* pch : model)
    for (MPCIter it = pch->begin_MPC(); it != pch->end_MPC(); ++it)
      equations.emplace(DOFkey((*it)->getSlave().node,(*it)->getSlave().dof),
                        std::make_pair(pch,*it));

  auto&& givesValue = [](const std::pair<ASMbase*,MPC*>& eq)
  {
    return eq.second->getSlave().coeff != 0.0 ||
           eq.first->dCode.find(eq.second) != eq.first->dCode.end();
  };

  auto&& heldAtZero = [&fixedDofs,&equations,&givesValue](const DOFkey& dof)
  {
    if (fixedDofs.find(dof) != fixedDofs.end())
      return true;

    const auto it = equations.find(dof);
    return it != equations.end() && it->second.second->getNoMaster() == 0 &&
           !givesValue(it->second);
  };

  auto&& carried = [&heldAtZero](const MPC* mpc)
  {
    std::vector<MPC::DOF> terms;
    for (size_t i = 0; i < mpc->getNoMaster(); i++)
      if (mpc->getMaster(i).coeff != 0.0 &&
          !heldAtZero({mpc->getMaster(i).node,mpc->getMaster(i).dof}))
        terms.push_back(mpc->getMaster(i));

    return terms;
  };

  struct Written
  {
    std::map<DOFkey,double> terms;
    double constant = 0.0;
    bool   known = true;
  };

  std::map<DOFkey,Written> written;
  std::function<const Written*(const DOFkey&,std::set<DOFkey>&)> writeOut =
    [&equations,&heldAtZero,&written,&writeOut]
    (const DOFkey& dof, std::set<DOFkey>& path) -> const Written*
  {
    const std::map<DOFkey,Written>::const_iterator done = written.find(dof);
    if (done != written.end())
      return done->second.known ? &done->second : nullptr;
    else if (!path.insert(dof).second)
      return nullptr;

    Written out;
    const std::map<DOFkey,std::pair<ASMbase*,MPC*>>::const_iterator eq =
      equations.find(dof);
    if (eq == equations.end() ||
        eq->second.first->dCode.find(eq->second.second) !=
        eq->second.first->dCode.end())
      out.known = false;
    else
    {
      const MPC* mpc = eq->second.second;
      out.constant = mpc->getSlave().coeff;
      for (size_t i = 0; i < mpc->getNoMaster() && out.known; i++)
      {
        const MPC::DOF& term = mpc->getMaster(i);
        const DOFkey key(term.node,term.dof);
        if (term.coeff == 0.0 || heldAtZero(key))
          continue;
        else if (equations.find(key) == equations.end())
        {
          if ((out.terms[key] += term.coeff) == 0.0)
            out.terms.erase(key);
        }
        else if (const Written* step = writeOut(key,path))
        {
          out.constant += term.coeff*step->constant;
          for (const std::pair<const DOFkey,double>& was : step->terms)
            if ((out.terms[was.first] += term.coeff*was.second) == 0.0)
              out.terms.erase(was.first);
        }
        else
          out.known = false;
      }
    }

    path.erase(dof);
    const bool known = out.known;
    const Written& kept = written.emplace(dof,std::move(out)).first->second;
    return known ? &kept : nullptr;
  };

  auto&& condition = [&equations](const DOFkey& dof) -> const MPC*
  {
    const auto it = equations.find(dof);
    return it == equations.end() ? nullptr : it->second.second;
  };

  auto&& follow = [&equations,&heldAtZero,&givesValue,&carried](DOFkey& dof,
                                                                double& coeff,
                                                                bool& held)
  {
    for (std::set<DOFkey> seen; seen.insert(dof).second;)
    {
      if (heldAtZero(dof))
        return;

      const auto it = equations.find(dof);
      if (it == equations.end())
        return;

      const std::vector<MPC::DOF> terms = carried(it->second.second);
      if (terms.size() > 1 || givesValue(it->second))
      {
        held = true;
        return;
      }
      else if (terms.empty())
      {
        coeff = 0.0;
        return;
      }

      coeff *= terms.front().coeff;
      if (coeff == 0.0)
        return;

      dof = { terms.front().node, terms.front().dof };
    }

    held = true;
  };

  auto&& same = [](double a, double b)
  {
    return std::fabs(a-b) <= 1.0e-12*std::max(std::fabs(a),std::fabs(b));
  };

  auto&& agree = [&same,&writeOut](const DOFkey& a, double fa,
                                   const DOFkey& b, double fb)
  {
    std::set<DOFkey> path;
    const Written* mine = writeOut(a,path);
    const Written* theirs = writeOut(b,path);
    if (!mine || !theirs)
      return false;

    const double scale = fb/fa;
    if (!same(mine->constant*scale,theirs->constant) ||
        mine->terms.size() != theirs->terms.size())
      return false;

    std::map<DOFkey,double>::const_iterator mit = mine->terms.begin();
    std::map<DOFkey,double>::const_iterator tit = theirs->terms.begin();
    for (; mit != mine->terms.end(); ++mit, ++tit)
      if (mit->first != tit->first || !same(mit->second*scale,tit->second))
        return false;

    return true;
  };

  auto&& reaches = [&condition,&heldAtZero](const DOFkey& from,
                                            const DOFkey& to)
  {
    std::set<DOFkey> seen;
    for (std::vector<DOFkey> stack(1,from); !stack.empty();)
    {
      const DOFkey dof = stack.back();
      stack.pop_back();
      if (dof == to)
        return true;
      else if (!seen.insert(dof).second || heldAtZero(dof))
        continue;

      if (const MPC* mpc = condition(dof))
        for (size_t i = 0; i < mpc->getNoMaster(); i++)
          if (mpc->getMaster(i).coeff != 0.0)
            stack.push_back({mpc->getMaster(i).node,mpc->getMaster(i).dof});
    }

    return false;
  };

  std::map<int,std::vector<std::pair<int,double>>> classes;
  for (int node : nodes)
    if (constrain(node).first)
      classes[root(node).first].emplace_back(node,root(node).second);

  struct End
  {
    ASMbase* owner;
    size_t   inod;
    int      id;
    int      dof;
    double   sign;
    bool     held;
  };

  struct Pending { DOFkey one, other; double mine, theirs; int id, nid; };
  std::vector<Pending> pending;

  struct Hold { ASMbase* owner; size_t inod; int dof; };
  std::vector<Hold> toHold;
  std::vector<std::pair<ASMbase*,MPC*>> toAdd;

  bool ok = true;
  for (const std::pair<const int,std::vector<std::pair<int,double>>>& cls :
       classes)
  {
    std::map<DOFkey,End> ends;
    bool vanishes = vanish.find(cls.first) != vanish.end();
    for (const std::pair<int,double>& node : cls.second)
    {
      double coeff = 1.0;
      bool held = false;
      DOFkey end(node.first,1);
      follow(end,coeff,held);
      if (coeff == 0.0)
      {
        vanishes = true;
        continue;
      }

      const std::pair<ASMbase*,size_t> at = constrain(end.first);
      if (!at.first)
        continue;

      vanishes = vanishes || heldAtZero({node.first,1}) || heldAtZero(end);
      End here = {at.first,at.second,end.first,end.second,
                  node.second/coeff,held};
      const double sign = here.sign;
      std::pair<std::map<DOFkey,End>::iterator,bool> there =
        ends.insert({end,here});
      const double was = there.first->second.sign;
      if (!there.second && std::fabs(was-sign) >
          1.0e-12*std::max(std::fabs(was),std::fabs(sign)))
        vanishes = true;
    }

    if (ends.empty())
      continue;

    if (vanishes)
    {
      for (const std::pair<const DOFkey,End>& end : ends)
        if (end.second.held)
        {
          std::cerr <<" *** ASMbase::resolveFlippedTies: Node "<< end.second.id
                    <<" it vanishes."<< std::endl;
          ok = false;
        }
        else if (end.second.owner->holdAtZero(end.second.inod,
                                              end.second.dof,false))
        {
          toHold.push_back({end.second.owner,end.second.inod,end.second.dof});
          fixedDofs.insert(end.first);
        }
        else
        {
          std::cerr <<" *** ASMbase::resolveFlippedTies: Node "<< end.second.id
                    <<" has no degree of freedom "<< end.second.dof << std::endl;
          ok = false;
        }

      continue;
    }

    const End* repr = &ends.begin()->second;
    for (const std::pair<const DOFkey,End>& end : ends)
      if (end.second.held && !repr->held)
        repr = &end.second;

    const DOFkey master(repr->id,repr->dof);
    for (const std::pair<const DOFkey,End>& end : ends)
      if (end.first == master)
        continue;
      else if (end.second.held)
        pending.push_back({master,end.first,repr->sign,end.second.sign,
                           repr->id,end.second.id});
      else if (reaches(master,end.first))
      {
        std::cerr <<" *** ASMbase::resolveFlippedTies: The constraints on node"
                  <<" "<< repr->id <<" are written in terms of node "
                  << end.second.id <<". Eliminating"
                  <<" one of the two is beyond this resolution."<< std::endl;
        ok = false;
      }
      else if (end.second.dof > end.second.owner->getNodalDOFs(end.second.inod)
               || repr->dof > repr->owner->getNodalDOFs(repr->inod))
      {
        std::cerr <<" *** ASMbase::resolveFlippedTies: The tie between nodes "
                  << repr->id <<" and "<< end.second.id <<" is written on a"
                  <<" degree of freedom one of them does not have."<< std::endl;
        ok = false;
      }
      else
      {
        MPC* cons = new MPC(end.second.id,end.second.dof);
        cons->addMaster(repr->id,repr->dof,end.second.sign/repr->sign,0.0);
        toAdd.emplace_back(end.second.owner,cons);
        equations.emplace(end.first,std::make_pair(end.second.owner,cons));
      }
  }

  for (const Pending& both : pending)
    if (!agree(both.one,both.mine,both.other,both.theirs))
    {
      std::cerr <<" *** ASMbase::resolveFlippedTies: Nodes "<< both.id
                <<" and "<< both.nid <<" carry one quantity, and both hold a"
                <<" value of their own already."<< std::endl;
      ok = false;
    }

  if (!ok)
  {
    for (const std::pair<ASMbase*,MPC*>& add : toAdd)
      delete add.second;

    return resolved(false);
  }

  for (const Hold& hold : toHold)
    hold.owner->holdAtZero(hold.inod,hold.dof);

  for (const std::pair<ASMbase*,MPC*>& add : toAdd)
  {
    MPC* cons = add.second;
    add.first->addMPC(cons);
  }

  return resolved(true);
}


MPCSet ASMbase::valuesComingLater (const ASM::PatchVec& model)
{
  MPCSet later;
  for (const ASMbase* pch : model)
    for (const MPCMap::value_type& code : pch->dCode)
      later.insert(code.first);

  return later;
}


bool ASMbase::mergeAndGetAllMPCs (const ASM::PatchVec& model, MPCSet& allMPCs)
{
  // Build the set of constraint equations over all patches in the model
  int nmerged = 0;
  int ndeleted = 0;
  if (model.size() == 1)
  {
    // A single-patch model has no interface to constrain a node from twice
    allMPCs.insert(model.front()->begin_MPC(),model.front()->end_MPC());
  }
  // In multi-patch models interface nodes may be constrained twice or more.
  // Resolve this such that allMPCs only contains the set of unique MPCs.
  else for (ASMbase* pch : model)
  {
    std::vector<MPC*> uniqueMPC;
    uniqueMPC.reserve(pch->getNoMPCs());
    for (MPC* mpc : pch->mpcs)
      if (std::pair<MPCIter,bool> ret = allMPCs.insert(mpc); ret.second)
	uniqueMPC.push_back(mpc);
      else
      {
	// Merge multiple constraint equations with common slave definition
	if ((*ret.first)->getSlave().coeff == 0.0 &&
	    (*ret.first)->getNoMaster() > 1 &&
	    (*ret.first)->merge(mpc))
	{
#if SP_DEBUG > 1
	  std::cout <<"Merging constraint "<< *mpc;
	  std::cout <<"Resulting constraint "<< **ret.first;
#endif
	  nmerged++;
	}
	else
	{
	  // The found constraint *ret.first is either a prescribed movement
	  // or a single-master constraint. Such MPCs are not to be merged but
	  // should superseed any multi-master constraints with matching slave.
#if SP_DEBUG > 1
	  std::cout <<"Deleted constraint "<< *mpc;
#endif
	  ndeleted++;
	}
	pch->dCode.erase(mpc);
	delete mpc;
      }

    if (uniqueMPC.size() < pch->getNoMPCs())
    {
      // Compress the MPC set for this patch removing duplicated entries
      pch->mpcs.clear();
      pch->mpcs.insert(uniqueMPC.begin(),uniqueMPC.end());
    }
  }

  // The assembly leaves out an equation whose slave is fixed, so such an
  // equation is not part of the loops resolved below. Which degrees of
  // freedom those are is asked once of every constraint here, and once more
  // of every one of them further down.
  std::set<std::pair<int,int>> fixedDofs;
  auto&& gatherFixed = [&model,&fixedDofs]()
  {
    fixedDofs.clear();
    for (const ASMbase* pch : model)
      for (BCVec::const_iterator bit = pch->begin_BC();
           bit != pch->end_BC(); ++bit)
      {
        const char code[6] = { bit->CX, bit->CY, bit->CZ,
                               bit->RX, bit->RY, bit->RZ };
        for (int dof = 1; dof <= 6; dof++)
          if (code[dof-1] == 0)
            fixedDofs.insert({bit->node,dof});
      }
  };

  auto&& fixed = [&fixedDofs](const MPC::DOF& dof)
  {
    return fixedDofs.find({dof.node,dof.dof}) != fixedDofs.end();
  };

  gatherFixed();

  for (MPC* mpc : allMPCs)
    for (size_t i = mpc->getNoMaster(); i > 0; i--)
      if (mpc->getMaster(i-1).coeff == 0.0)
        mpc->removeMaster(i-1);

  const MPCSet comingLater = ASMbase::valuesComingLater(model);

  using DOFkey = std::pair<int,int>;
  struct Link { DOFkey root; double coeff; bool deferred; };
  std::map<DOFkey,Link> parent;
  std::function<Link(const DOFkey&)> root =
    [&parent,&root](const DOFkey& key) -> Link
  {
    auto it = parent.find(key);
    if (it == parent.end() || it->second.root == key)
      return { key, 1.0, false };

    const Link r = root(it->second.root);
    it->second = { r.root, r.coeff*it->second.coeff,
                   r.deferred || it->second.deferred };
    return it->second;
  };

  bool ok = true;
  std::vector<MPC*> redundant;
  std::set<DOFkey> vanished;
  for (MPC* mpc : allMPCs)
    if (mpc->getNoMaster() == 1 && mpc->getMaster(0).coeff != 0.0 &&
        !fixed(mpc->getSlave()))
    {
      const MPC::DOF& slv = mpc->getSlave();
      const MPC::DOF& mst = mpc->getMaster(0);
      const Link rs = root({slv.node,slv.dof});
      const Link rm = root({mst.node,mst.dof});
      const bool offset = rs.deferred || rm.deferred || slv.coeff != 0.0 ||
                          comingLater.find(mpc) != comingLater.end();
      if (rs.root != rm.root) // slave = coeff*master, root to root
        parent[rs.root] = { rm.root, mst.coeff*rm.coeff/rs.coeff, offset };
      else if (offset)
      {
        std::cerr <<" *** ASMbase::mergeAndGetAllMPCs: Constraint "<< *mpc
                  <<"     closes a loop over an equation which carries a"
                  <<" constant of its own."<< std::endl;
        ok = false;
      }
      else
      {
        if (std::fabs(rs.coeff - mst.coeff*rm.coeff) > 1.0e-12)
        {
          std::cerr <<" *** ASMbase::mergeAndGetAllMPCs: Constraint "<< *mpc
                    <<"     contradicts the other constraints; the degrees of"
                    <<" freedom it relates are fixed."<< std::endl;
          vanished.insert(rs.root);
        }
        redundant.push_back(mpc);
      }
    }

  for (MPC* mpc : redundant)
  {
#if SP_DEBUG > 1
    std::cout <<"Deleted redundant constraint "<< *mpc;
#endif
    allMPCs.erase(mpc);
    for (ASMbase* pch : model)
      if (pch->mpcs.erase(mpc) > 0)
        pch->dCode.erase(mpc);
    delete mpc;
    ndeleted++;
  }

  for (const DOFkey& dof : vanished)
    for (ASMbase* pch : model)
      if (size_t inod = pch->getNodeIndex(dof.first); inod > 0)
      {
        if (!pch->holdAtZero(inod,dof.second))
        {
          std::cerr <<" *** ASMbase::mergeAndGetAllMPCs: Node "<< dof.first
                    <<" has no degree of freedom "<< dof.second <<" to hold"
                    <<" the zero its constraints leave it."<< std::endl;
          ok = false;
        }
        break;
      }

  ok = ASMbase::resolveFlippedTies(model) && ok;
  for (ASMbase* pch : model)
    allMPCs.insert(pch->begin_MPC(),pch->end_MPC());

  gatherFixed(); // both steps above may have fixed more of them

  for (MPCIter it = allMPCs.begin(); it != allMPCs.end();)
    if (fixed((*it)->getSlave()))
      it = allMPCs.erase(it);
    else
      ++it;

  if (nmerged > 0)
    IFEM::cout <<"Merged "<< nmerged <<" MPC equations."<< std::endl;
  if (ndeleted > 0)
    IFEM::cout <<"Deleted "<< ndeleted <<" MPC equations."<< std::endl;

#if SP_DEBUG > 1
  if (allMPCs.empty()) return ok;
  std::cout <<"\nMulti-point constraints:\n";
  for (const MPC* mpc : allMPCs) std::cout << *mpc;
#endif

  return ok;
}


/*!
  Recursive resolving of (possibly multi-level) chaining in the multi-point
  constraint (MPC) equations. If a master DOF in one MPC-equation is specified
  as a slave by another one, it is replaced by the master(s) of that other
  equation. Since an MPC-equation may couple nodes belonging to different
  patches, this method must have access to all patches in the model.

  If \a setPtrOnly is \e true, the MPC-equations are not modified.
  Instead the pointers to the next %MPC object in the chain is assigned for
  the master DOFs which are slaves in other MPCs.

  This is used in time-dependent/nonlinear simulators where the constraint
  coefficients might be updated due to time variation. The resolving is then
  done directly in the \a MMCEQ/TTCC arrays of the SAM object.
  \sa SAMpatch::updateConstraintEqs.
*/

void ASMbase::resolveMPCchains (const MPCSet& allMPCs,
                                const ASM::PatchVec& model, bool setPtrOnly)
{
#if SP_DEBUG > 1
  int count = 0;
  std::cout <<"\nResolving MPC chains"<< std::endl;
  for (MPC* mpc : allMPCs) std::cout << std::setw(4) << ++count <<": "<< *mpc;
  if (setPtrOnly) std::cout <<"\nResolved MPCs"<< std::endl;
  count = 0;
#endif

  // Recursive lambda function for resolving the chained MPC-equations.
  std::function<bool(MPC*)> resolve = [&allMPCs,&resolve](MPC* mpc)
  {
    if (!mpc) return false;

    bool resolved = false;
    for (size_t i = 0; i < mpc->getNoMaster();)
    {
      MPC master(mpc->getMaster(i).node,mpc->getMaster(i).dof);
      if (MPCIter cit = allMPCs.find(&master); cit != allMPCs.end())
      {
        // We have a master DOF which is a slave in another constraint equation.
        // Invoke resolve() recursively to ensure that all master DOFs of that
        // equation are not slaves themselves.
        resolve(*cit);

        // Remove current master specification
        double coeff = mpc->getMaster(i).coeff;
        mpc->removeMaster(i);

        // Add constant offset from the other equation
        mpc->addOffset(coeff*(*cit)->getSlave().coeff);

        // Add masters from the other equations
        // The factor of a substituted master is kept whatever its size: it
        // is as much of the equation as the one it was substituted for
        for (size_t j = 0; j < (*cit)->getNoMaster(); j++)
          mpc->addMaster((*cit)->getMaster(j).node,
                         (*cit)->getMaster(j).dof,
                         (*cit)->getMaster(j).coeff*coeff,0.0);
        resolved = true;
      }
      else
        i++;
    }

#if SP_DEBUG > 1
    if (resolved) std::cout <<"Resolved constraint: "<< *mpc;
#endif
    return resolved;
  };

  // Which equations a function gives a constant, asked once of the model
  const MPCSet comingLater = ASMbase::valuesComingLater(model);

  // Recursive lambda function for linking the chained MPC-equations.
  std::function<bool(MPC*)> resolveLnk =
    [&allMPCs,&model,&comingLater,&resolveLnk](MPC* mpc)
  {
    if (!mpc) return false;

    for (size_t i = 0; i < mpc->getNoMaster();)
    {
      int node = mpc->getMaster(i).node;
      int ldof = mpc->getMaster(i).dof;
      // A fixation code is one digit of a string of them, and reaches the
      // first six components of a node. One beyond those is not the
      // component its own digits spell, and no code holds it.
      if (ldof >= 1 && ldof <= 6)
        for (ASMbase* pch : model)
          if (pch->isFixed(node,ldof))
          {
            ldof = -1;
            break;
          }

      if (ldof > 0)
      {
        MPC master(node,ldof);
        MPCIter chain = allMPCs.find(&master);
        if (chain == allMPCs.end())
          i++; // Free master DOF
        else if (!resolveLnk(*chain))
          mpc->removeMaster(i); // This master DOF is fixed, remove from link
        else
          mpc->updateMaster(i++,*chain); // Set pointer to next MPC in chain
      }
      else
        mpc->removeMaster(i);
    }

    // A constraint whose constant a function gives still carries a zero here,
    // and holds its slave at whatever the function makes of it all the same
    return mpc->getNoMaster() > 0 || mpc->getSlave().coeff != 0.0 ||
           comingLater.find(mpc) != comingLater.end();
  };

  int nresolved = 0;
  for (MPC* mpc : allMPCs)
    if (setPtrOnly)
    {
      resolveLnk(mpc);
#if SP_DEBUG > 1
      count++;
      if (mpc->isChained() || mpc->getNoMaster() == 0)
        std::cout << std::setw(4) << count <<": "<< *mpc;
#endif
    }
    else if (resolve(mpc))
      nresolved++;

  if (nresolved > 0)
    IFEM::cout <<"Resolved "<< nresolved <<" MPC chains."<< std::endl;
}


void ASMbase::setNodeNumbers (const IntVec& nodes)
{
  for (size_t i = 0; i < nodes.size() && i < myMLGN.size(); i++)
    myMLGN[i] = 1 + nodes[i]; // Make node numbers 1-based
}


bool ASMbase::hasTimeDependentDirichlet (const std::map<int,RealFunc*>& func,
                                         const std::map<int,VecFunc*>& vfunc)
{
  std::map<int,RealFunc*>::const_iterator fit;
  std::map<int,VecFunc*>::const_iterator vfit;
  // A projection evaluates the function the positive code names, so a
  // condition it gives its value varies in time with that function too
  for (const MPCMap::value_type& cit : dCode)
    if ((fit = func.find(std::abs(cit.second))) != func.end())
    {
      if (!fit->second->isConstant())
        return true;
    }
    else if ((vfit = vfunc.find(std::abs(cit.second))) != vfunc.end())
    {
      if (!vfit->second->isConstant())
        return true;
    }

  return false;
}


bool ASMbase::updateDirichlet (const std::map<int,RealFunc*>& func,
                               const std::map<int,VecFunc*>& vfunc, double time,
                               const std::map<int,int>* g2l, bool tangent)
{
  std::map<int,RealFunc*>::const_iterator fit;
  std::map<int,VecFunc*>::const_iterator vfit;
  for (const MPCMap::value_type& cit : dCode)
  {
    size_t inod = this->getNodeIndex(cit.first->getSlave().node);
    if (inod < 1)
    {
      std::cerr <<" *** ASMbase::updateDirichlet: Invalid slave node in MPC, "
                << *cit.first;
      return false;
    }

    if (cit.second < 0 || this->isPiolaDirichlet(cit.second))
      continue; // Prescribed by the patch, direct evaluation would be wrong

    int node = cit.first->getSlave().node;
    if (g2l) node = utl::findKey(*g2l,node);
    Vec4 X(this->getCoord(inod),time,node);
    if ((fit = func.find(cit.second)) != func.end())
    {
      RealFunc& g = *fit->second;
      if (g.isZero())
        cit.first->setSlaveCoeff(0.0);
      else if (tangent)
        cit.first->setSlaveCoeff(g.timeDerivative(X));
      else
        cit.first->setSlaveCoeff(g(X));
    }
    else if ((vfit = vfunc.find(cit.second)) != vfunc.end())
    {
      int dof = cit.first->getSlave().dof;
      VecFunc& g = *vfit->second;
      if (g.isZero() || dof < 1 || dof > std::min(3,static_cast<int>(g.dim())))
        cit.first->setSlaveCoeff(0.0);
      else if (tangent)
        cit.first->setSlaveCoeff(g.timeDerivative(X)(dof));
      else
        cit.first->setSlaveCoeff(g(X)(dof));
    }
    else
    {
      std::cerr <<" *** ASMbase::updateDirichlet: Code "<< cit.second
                <<" is not associated with any function."<< std::endl;
      return false;
    }
  }

  return true;
}


void ASMbase::addNeighbor (ASMbase* pch)
{
  if (std::find(neighbors.begin(),neighbors.end(),pch) != neighbors.end())
    return;

  neighbors.push_back(pch);
  pch->neighbors.push_back(this);
}


bool ASMbase::collapseNodes (ASMbase& pch1, int node1, ASMbase& pch2, int node2)
{
  if (node1 < 1 || node1 > static_cast<int>(pch1.myMLGN.size())) return false;
  if (node2 < 1 || node2 > static_cast<int>(pch2.myMLGN.size())) return false;

  if (pch1.myMLGN[node1-1] > pch2.myMLGN[node2-1])
    pch1.mergeNodes(node1,pch2.myMLGN[node2-1],false);
  else if (pch2.myMLGN[node2-1] > pch1.myMLGN[node1-1])
    pch2.mergeNodes(node2,pch1.myMLGN[node1-1],false);
  else
    return false;

#if SP_DEBUG > 1
  std::cout <<"Node "<< node1 <<" in P"<< pch1.idx+1
            <<" and Node "<< node2 <<" in P"<< pch2.idx+1
            <<" assigned common global node number "
            << pch1.MLGN[node1-1] << std::endl;
#endif

  return true;
}


bool ASMbase::mergeNodes (size_t inod, int globalNum, bool verbose)
{
  if (inod < 1 || inod > myMLGN.size())
    return false;

  int oldNum = myMLGN[inod-1];
  if (oldNum == globalNum)
    return false;

  if (verbose)
    IFEM::cout <<"  ** Merging duplicated nodes "<< globalNum <<" and "<< oldNum
               <<" at X="<< this->getCoord(inod) << std::endl;

  IntMap old2New;
  myMLGN[inod-1] = old2New[oldNum] = globalNum;
  for (ASMbase* pch : neighbors)
    pch->renumberNodes(old2New,{},1);

  return this->renumberNodes(old2New);
}


int ASMbase::renumberNodes (const ASM::PatchVec& model, IntMap& old2new)
{
  for (const ASMbase* pch : model)
    if (!pch->shareFE)
      for (int n : pch->myMLGN)
        old2new[n] = n;

  int n = 0, renum = 0;
  for (std::pair<const int,int>& node : old2new)
    if (node.second > ++n)
    {
      node.second = n;
      renum++;
    }

  if (renum > 0)
    for (ASMbase* pch : model)
      for (int& node : pch->myMLGN)
        utl::renumber(node,old2new);

  return renum;
}


int ASMbase::renumberNodes (IntMap& old2new, int& nNod)
{
  int renum = 0;
  if (!shareFE)
    for (int& node : myMLGN)
      if (utl::renumber(node,nNod,old2new))
        renum++;

  if (renum == 0 && !MLGN.empty())
    nNod = std::max(nNod,*std::max_element(MLGN.begin(),MLGN.end()));

  return renum;
}


/*!
  This method renumbers the global node numbers referred by the boundary
  condition- and multi-point constraint equation objects in the patch,
  according to the provided mapping \a old2new.

  The nodes themselves (in \ref MLGN) are assumed already to be up to date,
  unless \a renumGN is greater than zero. If \a renumGN equals one,
  all node numbers are assumed present in the \a old2new mapping
  and an error is flagged if that is not the case.

  If \a renumGN is less than zero, the element connectivities are also updated
  such that that only the first instance of a duplicated node is referred.
*/

bool ASMbase::renumberNodes (const IntMap& old2new, const IntVec& new2old,
                             int renumGN, IntMap* degenElm)
{
  bool renumAll = old2new.size() > 1 && renumGN < 2;
#ifdef SP_DEBUG
  bool printInvalidNodes = renumAll;
#else
  bool printInvalidNodes = false;
#endif

  int invalid = 0;
  if (renumGN > 0)
    for (int& node : myMLGN)
      if (!utl::renumber(node,old2new,printInvalidNodes) && renumAll)
        ++invalid;

  for (BCVec::iterator bit = BCode.begin(); bit != BCode.end();)
    if (utl::renumber(bit->node,old2new,printInvalidNodes))
      ++bit;
    else
    {
      if (renumAll)
        bit = BCode.erase(bit); // Remove fixation codes on non-existing node
      else
        ++bit;
      ++invalid;
    }

  for (MPC* mpc : mpcs)
    invalid += mpc->renumberNodes(old2new,printInvalidNodes);

  if (invalid > 0 && renumAll)
  {
    std::cerr <<" *** "<< invalid <<" invalid nodes found while renumbering\n";
    return false;
  }
  else if (renumGN >= 0)
    return true;

  for (size_t i = 0; i < MLGN.size(); i++)
  {
    int replaceEl = 0;
    for (size_t j = i+1; j < MLGN.size(); j++)
      if (MLGN[j] == MLGN[i])

        // Two nodes with common global node numbers are detected.
        // Update the nodal point correspondance table for all elements
        // referring to the second node (j), replacing it with (i).
        for (size_t iel = 0; iel < myMNPC.size(); iel++)
        {
          IntVec& mnpc = myMNPC[iel];
          for (size_t k = 0; k < mnpc.size(); k++)
            if (mnpc[k] == static_cast<int>(j))
            {
              mnpc[k] = i;
              replaceEl++;
              int collapsed = 0;
              if (mnpc.size() == 3) // Check for degenerated triangle
                for (size_t l = k+1; l < k+3 && collapsed == 0; l++)
                  if (mnpc[l%3] == mnpc[k]) collapsed = k+1;

              if (collapsed)
              {
                IFEM::cout <<"  ** Collapsed triangular element "
                           << myMLGE[iel] <<" (ignored)"<< std::endl;
                if (degenElm) // Tag the other two element nodes with the
                  // global number of the collapsed element, for visualisation
                  for (int l = collapsed; l < collapsed+2; l++)
                    degenElm->insert({MLGN[mnpc[l%3]],myMLGE[iel]});
                myMLGE[iel] = 0;
              }
            }
        }

    if (replaceEl > 0)
      IFEM::cout <<"   * Changed connectivity to node "<< new2old[MLGN[i]-1]
                 <<" in "<< replaceEl <<" elements."<< std::endl;
  }

  return true;
}


void ASMbase::shiftGlobalNodeNums (int nshift)
{
  for (int& node : myMLGN)
    node += nshift;

  for (BC& bc : BCode)
    bc.node += nshift;

  for (MPC* mpc : mpcs)
    mpc->shiftNodes(nshift);
}


void ASMbase::shiftGlobalElmNums (int eshift)
{
  for (int& iel : myMLGE)
    iel += eshift;
}


void ASMbase::extractElmRes (const Vector& globRes, Vector& elmRes,
                             size_t internalFirst) const
{
  elmRes.clear();
  elmRes.reserve(MLGE.size());

  size_t jel = internalFirst;
  for (size_t i = 0; i < MLGE.size(); i++)
    if (MLGE[i] > 0 && MNPC[i].size() > 1)
    {
      size_t idx = internalFirst ? jel++ : MLGE[i];
      elmRes.push_back(idx <= globRes.size() ? globRes(idx) : 0.0);
    }
}


void ASMbase::extractElmRes (const Matrix& globRes, Vector& elmRes,
                             size_t irow) const
{
  elmRes.clear();
  elmRes.reserve(MLGE.size());

  for (size_t i = 0; i < MLGE.size(); i++)
    if (MLGE[i] > 0 && MNPC[i].size() > 1)
    {
      if (size_t icol = MLGE[i]; icol <= globRes.cols())
        elmRes.push_back(globRes(irow,icol));
      else
        elmRes.push_back(0.0);
    }
}


bool ASMbase::extractNodalVec (const RealArray& globRes, RealArray& nodeVec,
                               const int* madof, int ngnod, int inod) const
{
  nodeVec.clear();
  if (ngnod == 0)
  {
    std::cerr <<" *** ASMbase::extractNodalVec: Empty MADOF array."<< std::endl;
    return false;
  }

#ifdef INDEX_CHECK
  const int maxDof = globRes.size();
#endif
  const int maxNod = ngnod == -2 ? nnod : MLGN.size();
  const int pchNod = inod > 0 ? 1 : maxNod;
  nodeVec.reserve(nf*pchNod);
  for (int i = 0; i < pchNod; i++)
  {
    if (i > 0 || inod < 1)
      inod = MLGN[i]; // Extract for all patch nodes
    else if (inod <= maxNod)
      inod = MLGN[inod-1]; // Extract only for the specified node
    else
    {
      std::cerr <<" *** ASMbase::extractNodalVec: Local node "<< inod
                <<" is out of range [1,"<< maxNod <<"]."<< std::endl;
      return false;
    }
    if (inod < 1 || (inod > ngnod && ngnod > 0))
    {
      std::cerr <<" *** ASMbase::extractNodalVec: Global node "<< inod;
      if (ngnod > 0)
        std::cerr <<" is out of range [1,"<< ngnod <<"]."<< std::endl;
      else
        std::cerr <<" is out of range."<< std::endl;
      return false;
    }
    int idof = madof[inod-1] - 1;
    int jdof = madof[inod] - 1;
    if (idof == jdof)
      continue; // DOF-less node
#ifdef INDEX_CHECK
    else if (idof < 0 || idof > jdof || jdof > maxDof)
    {
      std::cerr <<" *** ASMbase::extractNodalVec: Global DOFs "
                << idof+1 <<"..."<< jdof
                <<" out of range [1,"<< maxDof <<"]."<< std::endl;
      return false;
    }
#endif
    nodeVec.insert(nodeVec.end(),globRes.data()+idof,globRes.data()+jdof);
  }

  return true;
}


bool ASMbase::injectNodalVec (const RealArray& nodeVec, RealArray& globVec,
                              const IntVec& madof, int basis) const
{
  if (madof.empty())
  {
    std::cerr <<" *** ASMbase::injectNodalVec: Empty MADOF array."<< std::endl;
    return false;
  }

#ifdef INDEX_CHECK
  int maxNod = madof.size();
  int maxDof = globVec.size();
#endif
  size_t i = 0, ldof = 0;
  char bType = basis == 1 ? 'D' : 'P'+basis-2;
  for (int inod : MLGN)
    if (basis == 0 || this->getNodeType(++i) == bType)
    {
#ifdef INDEX_CHECK
      if (inod < 1 || inod > maxNod)
      {
        std::cerr <<" *** ASMbase::injectNodalVec: Node "<< inod
                  <<" is out of range [1,"<< maxNod <<"]."<< std::endl;
        return false;
      }
#endif
      int idof = madof[inod-1] - 1;
      int ndof = madof[inod] - 1 - idof;
      if (ndof == 0)
        continue; // DOF-less node
#ifdef INDEX_CHECK
      else if (ndof < 0 || ldof+ndof > nodeVec.size())
      {
        std::cerr <<" *** ASMbase::injectNodalVec: Local DOF "<< ldof+ndof
                  <<" is out of range [1,"<< nodeVec.size() <<"]"<< std::endl;
        return false;
      }
      else if (idof+ndof > maxDof)
      {
        std::cerr <<" *** ASMbase::injectNodalVec: Global DOF "<< idof+ndof
                  <<" is out of range [1,"<< maxDof <<"]"<< std::endl;
        return false;
      }
#endif
      std::copy(nodeVec.begin()+ldof, nodeVec.begin()+ldof+ndof,
                globVec.begin()+idof);
      ldof += ndof;
    }

  return true;
}


bool ASMbase::injectNodalVec (const RealArray& nodeVec, RealArray& globVec,
                              const int* madof, int inod) const
{
  if (inod < 1 || inod > static_cast<int>(MLGN.size()))
  {
    std::cerr <<" *** ASMbase::injectNodalVec: Node index "<< inod
              <<" is out of range. [1,"<< MLGN.size() <<"]."<< std::endl;
    return false;
  }

  inod = MLGN[inod-1]; // Inject only for the specified node

  int idof = madof[inod-1] - 1;
  int ndof = madof[inod] - 1 - idof;
  if (ndof == 0)
    return true; // DOF-less node, do nothing

#ifdef INDEX_CHECK
  int maxDof = globVec.size();
  if (idof < 0 || ndof < 0 || idof+ndof > maxDof)
  {
    std::cerr <<" *** ASMbase::injectNodalVec: Global DOFs "
              << idof+1 <<"..."<< idof+ndof
              <<" out of range [1,"<< maxDof <<"]."<< std::endl;
    return false;
  }
  else if (ndof > static_cast<int>(nodeVec.size()))
  {
    std::cerr <<" *** ASMbase::injectNodalVec: Nodal array too short "
              << nodeVec.size() <<" < "<< ndof <<"."<< std::endl;
    return false;
  }
#endif
  std::copy(nodeVec.begin(), nodeVec.begin()+ndof, globVec.begin()+idof);
  return true;
}


void ASMbase::extractNodeVec (const RealArray& globRes, RealArray& nodeVec,
                              unsigned char nndof, int basis) const
{
  if (nndof == 0) nndof = nf;

  // Don't extract the Lagrange multipliers, if any
  size_t nNod = myLMs.empty() ? MLGN.size() : *myLMs.begin()-1;

#ifdef INDEX_CHECK
  int maxDof = globRes.size();
#endif
  nodeVec.resize(nndof*nNod);
  double* nodeP = nodeVec.data();
  for (size_t i = 1; i <= nNod; i++, nodeP += nndof)
  {
    // Note: If nndof==1 (scalar field) we should ignore possibly added nodes
    // due to Dirichlet conditions defined in local axes because these nodes are
    // assumed not to have entries in the globRes vector. In that case, we use
    // the "real" node at that location instead (see, e.g., ASMs2D::getNodeID).
    // The same is assumed if basis < 0 on input (for vector fields) HACK!
    int lastDof = nndof*this->getNodeID(i, nndof == 1 || basis < 0);
#ifdef INDEX_CHECK
    if (lastDof < 1 || lastDof > maxDof)
      std::cerr <<" *** ASMbase::extractNodeVec: Global DOF "<< lastDof
                <<" is out of range [1,"<< maxDof <<"]."<< std::endl;
#endif
    memcpy(nodeP,globRes.data()+lastDof-nndof,nndof*sizeof(double));
  }
}


bool ASMbase::injectNodeVec (const RealArray& nodeVec, RealArray& globRes,
                             unsigned char nndof, int) const
{
  if (nndof == 0) nndof = nf;

  // Don't inject the Lagrange multipliers, if any
  size_t nNod = myLMs.empty() ? MLGN.size() : *myLMs.begin()-1;
  int maxDof = globRes.size();

  if (nodeVec.size() != nNod*nndof)
  {
    std::cerr <<" *** ASMbase::injectNodeVec:: Invalid patch vector, size = "
              << nodeVec.size() <<" != "<< nNod*nndof << std::endl;
    return false;
  }

  const double* nodeP = nodeVec.data();
  for (size_t i = 0; i < nNod; i++, nodeP += nndof)
    if (int lastDof = nndof*MLGN[i]; lastDof > 0 && lastDof <= maxDof)
      memcpy(globRes.data()+lastDof-nndof,nodeP,nndof*sizeof(double));
#ifdef SP_DEBUG
    else // This is most likely OK, print message only in debug mode
      std::cerr <<" *** ASMbase::injectNodeVec: Global DOF "<< lastDof
                <<" is out of range [1,"<< maxDof <<"]."<< std::endl;
#endif

  return true;
}


bool ASMbase::getSolution (Matrix& sField, const Vector& locSol,
                           const IntVec& nodes) const
{
  int maxNod = MLGN.size();
  sField.resize(nf,nodes.size());
  for (size_t i = 0; i < nodes.size(); i++)
    if (nodes[i] < 1 || nodes[i] > maxNod)
    {
      std::cerr <<" *** ASMbase::getSolution: Node #"<< nodes[i]
		<<" is out of range [1,"<< maxNod <<"]."<< std::endl;
      return false;
    }
    else if (this->isLMn(nodes[i]))
    {
      std::cerr <<"  ** ASMbase::getSolution: Node #"<< nodes[i]
		<<" is a Lagrange multiplier, returning 0.0."<< std::endl;
      sField.fillColumn(i+1,RealArray(nf,0.0));
    }
    else
      sField.fillColumn(i+1,locSol.ptr()+nf*nodes[i]-nf);

  return true;
}


/*!
  This method calculates the updated (control point) coordinates of current
  element by adding the current displacement vector stored as the first vector
  in \a eVec to the nodal coordinates of the reference configuration.
  The result is stored as the last vector in \a eVec, unless \a force2nd
  is \e true and \a eVec already contains two or more vectors.
  In that case the second vector will be overwritten
*/

bool ASMbase::deformedConfig (const Matrix& Xnod, Vectors& eVec, bool force2nd)
{
  if (eVec.empty() || eVec.front().empty())
    return true; // No primary solution yet, silently OK

  const Vector& eV = eVec.front();
  size_t nsd = Xnod.rows();
  size_t nen = Xnod.cols();
  size_t npv = nen > 0 ? eV.size()/nen : 0;
  if (npv < nsd || npv*nen != eV.size())
  {
    std::cerr <<" *** ASMbase::deformedConfig: Inconsistent size of "
              <<" nodal coordinate and displacement arrays "
              << eV.size() <<", "<< Xnod.size() << std::endl;
    return false;
  }

  Vector Xdef(Xnod);
  if (npv == nsd)
    Xdef.add(eV);
  else for (size_t i = 0; i < nsd; i++)
    Xdef.add(eV,1.0,i,nsd,i,nsd);

  size_t iVec = 1;
  if (force2nd && eVec.size() >= 2)
    eVec[iVec].swap(Xdef);
  else
  {
    iVec = eVec.size();
    eVec.push_back(Xdef);
  }

#if SP_DEBUG > 2
  std::cout <<"Element solution vector "<< iVec+1 << eVec[iVec];
#endif
  return true;
}


int ASMbase::searchCtrlPt (RealArray::const_iterator cit,
                           RealArray::const_iterator end,
                           const Vec3& X, int dimension, double xtol) const
{
  Vec3 Xnod;
  double distance = 0.0;
  size_t inod = 0, iclose = 0;
  for (int i = 0; cit != end; ++cit, i++)
  {
    if (i < nsd) Xnod[i] = *cit;
    if (i+1 == dimension)
    {
      i = -1;
      inod++;
      if (X.equal(Xnod,xtol))
        if (iclose == 0 || (X-Xnod).length() < distance)
        {
          // In case of a very fine grid where several control points might
          // be withing the tolerance, choose the closest point
          iclose = inod;
          distance = (X-Xnod).length();
        }
    }
  }

  return iclose;
}


int ASMbase::getNoGaussPt (int p, bool neumann) const
{
  if (nGauss <= -p)
    return 0;
  else if (nGauss > 0 && nGauss < 11)
    return nGauss;
  else if (neumann)
    return p;

  return p + nGauss%10;
}


bool ASMbase::evalSolution (Matrix&, const Vector&, const int*, int, bool) const
{
  return Aerror("evalSolution(Matrix&,const Vector&,const int*,int,bool)");
}


bool ASMbase::evalSolution (Matrix&, const Vector&,
                            const RealArray*, bool, int, int) const
{
  return Aerror("evalSolution(Matrix&,const Vector&,const RealArray*,bool,int,int)");
}


bool ASMbase::evalSolutionPiola (Matrix&, const Vector&,
                                 const RealArray*, bool, bool) const
{
  return Aerror("evalSolutionPiola(Matrix&,const Vector&,const RealArray*,bool,bool)");
}


bool ASMbase::evalSolution (Matrix&, const IntegrandBase&,
                            const int*, char) const
{
  return Aerror("evalSolution(Matrix&,const IntegrandBase&,const int*,char)");
}


bool ASMbase::evalSolution (Matrix&, const IntegrandBase&,
                            const RealArray*, bool) const
{
  return Aerror("evalSolution(Matrix&,const IntegrandBase&,const RealArray*)");
}


bool ASMbase::evalSolution (Matrix& sField, const IntegrandBase& integrand,
                            const IntVec& elements) const
{
  if (elements.empty())
    return this->evalSolution(sField,integrand,nullptr,true);

  return Aerror("evalSolution(Matrix&,const IntegrandBase&,const IntVec&)");
}


bool ASMbase::evaluate (const ASMbase*, const Vector&, RealArray&, int) const
{
  return Aerror("evaluate(const ASMbase*,const Vector&,RealArray&,int)");
}


bool ASMbase::evaluate (const Field*, RealArray&, int) const
{
  return Aerror("evaluate(const Field*,RealArray&,int)");
}


bool ASMbase::evaluate (const FunctionBase*, RealArray&, int, double) const
{
  return Aerror("evaluate(const FunctionBase*,RealArray&,int,double)");
}


size_t ASMbase::getNoViz (const int*) const
{
  return Aerror("getNoViz(const int*)");
}


bool ASMbase::writeLagBasis (std::ostream& os, const char* type) const
{
  os << "# LAGRANGIAN nodes=" << this->getNoNodes()
     << " elements=" << this->getNoElms()
     << " type=" << type << "\n";
  for (size_t i = 1; i <= this->getNoNodes(); ++i)
    os << this->getCoord(i) << "\n";
  for (const IntVec& mnpc : MNPC)
    for (size_t i = 0; i < mnpc.size(); ++i)
      os << mnpc[i] << (i+1 == mnpc.size() ? '\n' : ' ');

  return true;
}


void ASMbase::getBoundaryElms (int lIndex, IntVec& elms,
                               int orient, bool local) const
{
  this->findBoundaryElms(elms,lIndex,orient);
  if (local) return;

  for (int& elm : elms)
    elm = MLGE[elm]-1;
}


bool ASMbase::isElementActive (int iel, double time) const
{
  return this->getAge(iel,time) >= 0.0;
}


bool ASMbase::inActiveElement (int iel, double time) const
{
  return this->getAge(iel,time,ASM::includeNeighbor_L2) < 0.0;
}


/*!
  If \a time is negative, the cached value \ref active (computed from an earlier
  call with non-negative time) is used instead. This enables the usage of this
  method also by callers where the current time is not available.
*/

bool ASMbase::inActive (double time) const
{
  if (time < 0.0)
    return !active;
  else if (myElActive)
  {
    active = false;
    for (size_t iel = 0; iel < nel && !active; iel++)
      if (MLGE[iel] > 0 && time+1.0e-12 > (*myElActive)(1+iel))
        active = true; // we have at least one active element
  }
  else if (myActiveEls)
    active = !myActiveEls->empty();
  else
    active = true;

  return !active;
}


double ASMbase::getAge (int iel, double time, bool includeNeighbor) const
{
  if (iel < 0 || iel >= static_cast<int>(MLGE.size()))
    return -1001.0; // element index out of range

  if (MLGE[iel] < 1)
    return -1002.0; // element with zero extension

  if (myActiveEls && utl::findIndex(*myActiveEls,MLGE[iel]) < 0)
    return -1003.0; // deactivated element

  // Negative time may occur in snap-through analysis using the
  // path-following simulation driver, where time is the current load parameter
  if (time < 0.0) time = 0.0; // reset to zero to avoid element deactivation

  if (!myElActive)
    return time; // no birth time, age equals current time

  double elmAge = time - (*myElActive)(1+iel);
  if (elmAge < -1.0e-12 && includeNeighbor)
  {
    // This element is not born yet, but check its neighbors.
    // First, construct node-to-element connectivities for this patch.
#pragma omp critical (ASMbase_MNEC)
    if (MNEC.empty())
      const_cast<ASMbase*>(this)->invertConnectivities();

    // Check if this element is connected to other elements already born,
    // then consider this an active element as well
    for (int inod : MNPC[iel])
      for (int jel : MNEC[inod])
        if (jel != iel && this->isElementActive(jel,time))
          return 0.0; // connected to an active element
  }
  return elmAge < -1.0e-12 || elmAge > 0.0 ? elmAge : 0.0;
}


bool ASMbase::isElementInPartition (int iel) const
{
  return myElms.empty() || utl::findIndex(myElms,iel) >= 0;
}


int ASMbase::getNodeSetIdx (const std::string& setName) const
{
  int idx = 1;
  for (const ASM::NodeSet& ns : nodeSets)
    if (ns.first == setName)
      return idx;
    else
      ++idx;

  return 0;
}


const IntVec& ASMbase::getNodeSet (int idx) const
{
  int count = 0;
  for (const ASM::NodeSet& ns : nodeSets)
    if (++count == idx)
      return ns.second;

  return Empty;
}


IntVec& ASMbase::getNodeSet (const std::string& setName, int& idx)
{
  idx = 1;
  for (ASM::NodeSet& ns : nodeSets)
    if (ns.first == setName)
      return ns.second;
    else
      ++idx;

  nodeSets.emplace_back(setName,IntVec());
  return nodeSets.back().second;
}


/*!
  If \a inod is negative, the absolute value is taken as the external node ID.
  Otherwise, it is taken as the 1-based internal node index within the patch.
*/

bool ASMbase::isInNodeSet (int iset, int inod) const
{
  if (iset < 1 || iset > static_cast<int>(nodeSets.size()))
    return false;

  if (inod < 0)
    inod = this->getNodeIndex(-inod);

  return utl::findIndex(nodeSets[iset-1].second,inod) >= 0;
}


int ASMbase::parseNodeSet (const std::string& setName, const char* cset,
                           bool assumeZeroBased)
{
  int iset = this->getNodeSetIdx(setName)-1;
  if (iset < 0)
  {
    iset = nodeSets.size();
    nodeSets.emplace_back(setName,IntVec());
  }

  utl::parseIntegers(nodeSets[iset].second,cset);
  if (assumeZeroBased)
    for (int& n : nodeSets[iset].second)
      ++n;

  return 1+iset;
}


void ASMbase::convertNodeSets ()
{
  if (nodeSets.empty())
    return;

  IFEM::cout <<"Node sets in patch P"<< idx+1 <<": "<< nodeSets.size();
  for (ASM::NodeSet& ns : nodeSets)
  {
    size_t nidx = 0;
    for (int nodeNo : ns.second)
      if (nodeNo > 0)
      {
        if (int inod = this->getNodeIndex(nodeNo); inod > 0)
          ns.second[nidx++] = inod;
        else
          IFEM::cout <<"\n  ** Warning: Non-existing node number "<< nodeNo
                     <<" in set \""<< ns.first <<"\" (ignored).";
      }

    if (nidx < ns.second.size())
      ns.second.resize(nidx);
    IFEM::cout <<"\n\t\""<< ns.first <<"\": "<< ns.second.size();
    if (!ns.second.empty())
      IFEM::cout <<" ["
                 << *std::min_element(ns.second.begin(),ns.second.end()) <<","
                 << *std::max_element(ns.second.begin(),ns.second.end()) <<"]";
  }
  IFEM::cout << std::endl;
}
