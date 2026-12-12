// $Id$
//==============================================================================
//!
//! \file DomainDecomposition.C
//!
//! \date Feb 23 2016
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Domain decomposition partitioning for FE models.
//!
//==============================================================================

#include "DomainDecomposition.h"
#include "ASMstruct.h"
#include "ASM2D.h"
#include "ASM3D.h"
#include "ASMunstruct.h"
#include "LinSolParams.h"
#include "ProcessAdm.h"
#include "Profiler.h"
#include "SAMpatch.h"
#include "SIMbase.h"
#include "IntegrandBase.h"
#include "Utilities.h"
#include "Vec3.h"
#include "IFEM.h"
#include <functional>
#include <numeric>

#ifdef HAS_ZOLTAN
#define OLD_MPI HAVE_MPI
#undef HAVE_MPI
#include <zoltan.h>
#undef HAVE_MPI
#define HAVE_MPI OLD_MPI
#endif


namespace {

// Returns true if a basis (1-based) of a patch is shared over the vertex,
// edge or face of dimension dim and local index lIdx. All patches meeting at
// a vertex, or along an edge of a volume, share the basis which is continuous
// over every boundary containing it. A basis tied over only some of them is
// shared by fewer patches, through the connections of those boundaries.

bool sharedBasis (const ASMbase* pch, int dim, int lIdx, size_t basis)
{
  const int ndim = pch->getNoParamDim();
  if (dim+1 == ndim)
    return pch->isContinuousOverBoundary(lIdx,basis);

  // The edges of a volume run along u for 1-4, v for 5-8 and w for 9-12,
  // and lie on the faces with the other two through directions
  const int along = dim == 1 ? (lIdx-1)/4 + 1 : 0;
  for (int face = 1; face <= 2*ndim; ++face)
    if ((face+1)/2 != along && !pch->isContinuousOverBoundary(face,basis))
      return false;

  return true;
}

}


DomainDecomposition::
OrientIterator::OrientIterator (const ASMbase* pch,
                                int orient, int lIdx, int basis, int dim)
{
  if (dim == 0) {
    nodes.resize(1,0);
    return;
  }

  int nsd = pch->getNoSpaceDim();
  if (dynamic_cast<const ASMunstruct*>(pch)) {
    if (nsd == 3 && dim == 1) {
      pch->getBoundary1Nodes(lIdx, nodes, basis, -1, true);
      std::iota(nodes.begin(), nodes.end(), 0);
    } else if (nsd == 2 || dim == 2) {
      pch->getBoundaryNodes(lIdx, nodes, basis);
      if (orient == 0 || dim == 2)
        std::iota(nodes.begin(), nodes.end(), 0);
      else
        std::iota(nodes.rbegin(), nodes.rend(), 0);
    }
    return;
  }

  const ASMstruct* spch = dynamic_cast<const ASMstruct*>(pch);
  int n1, n2, n3;
  spch->getSize(n1,n2,n3,basis);
  if (nsd == 3) {
    if (dim == 1) {
      if (lIdx <= 4)
        nodes.resize(n1);
      else if (lIdx <= 8)
        nodes.resize(n2);
      else
        nodes.resize(n3);

      if (orient == 0)
        std::iota(nodes.begin(), nodes.end(), 0);
      else
        std::iota(nodes.rbegin(), nodes.rend(), 0);

      return;
    }

    int dim1, dim2;
    if (lIdx == 1 || lIdx == 2)
      dim1 = n2, dim2 = n3;
    else if (lIdx == 3 || lIdx == 4)
      dim1 = n1, dim2 = n3;
    else //if (lIdx == 5 || lIdx == 6)
      dim1 = n1, dim2 = n2;

    nodes.resize(dim1*dim2);
    using NodeOrder = std::function<std::pair<int,int>(int dim1, int dim2, int n)>;
#define PAIR(x, y) [](int dim1, int dim2, int n) { return std::make_pair(x,y); }
    const std::vector<NodeOrder> orders  = {PAIR(n*dim1,              1),  // 0 1 2 3 4 5 6 7 8
                                            PAIR((dim2-n-1)*dim1,     1),  // 6 7 8 3 4 5 0 1 2
                                            PAIR((n+1)*dim1-1,       -1),  // 2 1 0 5 4 3 8 7 6
                                            PAIR(dim1*dim2-n*dim1-1, -1),  // 8 7 6 5 4 3 2 1 0
                                            // The neighbour runs along
                                            // our second direction first
                                            PAIR(n,                dim2),  // 0 3 6 1 4 7 2 5 8
                                            PAIR(dim2-n-1,         dim2),  // 2 5 8 1 4 7 0 3 6
                                            PAIR((dim1-1)*dim2+n, -dim2),  // 6 3 0 7 4 1 8 5 2
                                            PAIR(dim2*dim1-n-1,   -dim2)}; // 8 5 2 7 4 1 6 3 0
#undef PAIR

    auto it = nodes.begin();
    for (int n = 0; n < dim2; ++n) {
      auto order = orders[orient](dim1, dim2, n);
      for (int i = 0; i < dim1; ++i, ++it, order.first += order.second)
        *it = order.first;
    }
  } else {
    if (lIdx == 1 || lIdx == 2)
      nodes.resize(n2);
    else
      nodes.resize(n1);

    if (orient == 0)
      std::iota(nodes.begin(), nodes.end(), 0);
    else
      std::iota(nodes.rbegin(), nodes.rend(), 0);
  }
}


DomainDecomposition::
OrientIterator::OrientIterator (const ASMbase* pch, int orient, int lIdx)
{
  if (!pch)
    return;

  const ASMstruct* spch = dynamic_cast<const ASMstruct*>(pch);
  if (!spch) {
    nodes.resize(pch->getNoBoundaryElms(lIdx, pch->getNoSpaceDim()-1));
    std::iota(nodes.begin(), nodes.end(), 0);
    return;
  }

  int nsd = pch->getNoSpaceDim();

  int n1, n2, n3;
  spch->getNoStructElms(n1,n2,n3);
  if (nsd == 3) {
    int dim1, dim2;
    if (lIdx == 1 || lIdx == 2)
      dim1 = n2, dim2 = n3;
    else if (lIdx == 3 || lIdx == 4)
      dim1 = n1, dim2 = n3;
    else //if (lIdx == 5 || lIdx == 6)
      dim1 = n1, dim2 = n2;

    nodes.resize(dim1*dim2);
    using NodeOrder = std::function<std::pair<int,int>(int dim1, int dim2, int n)>;
#define PAIR(x, y) [](int dim1, int dim2, int n) { return std::make_pair(x,y); }
    const std::vector<NodeOrder> orders  = {PAIR(n*dim1,              1),  // 0 1 2 3 4 5 6 7 8
                                            PAIR((dim2-n-1)*dim1,     1),  // 6 7 8 3 4 5 0 1 2
                                            PAIR((n+1)*dim1-1,       -1),  // 2 1 0 5 4 3 8 7 6
                                            PAIR(dim1*dim2-n*dim1-1, -1),  // 8 7 6 5 4 3 2 1 0
                                            // The neighbour runs along
                                            // our second direction first
                                            PAIR(n,                dim2),  // 0 3 6 1 4 7 2 5 8
                                            PAIR(dim2-n-1,         dim2),  // 2 5 8 1 4 7 0 3 6
                                            PAIR((dim1-1)*dim2+n, -dim2),  // 6 3 0 7 4 1 8 5 2
                                            PAIR(dim2*dim1-n-1,   -dim2)}; // 8 5 2 7 4 1 6 3 0
#undef PAIR

    auto it = nodes.begin();
    for (int n = 0; n < dim2; ++n) {
      auto order = orders[orient](dim1, dim2, n);
      for (int i = 0; i < dim1; ++i, ++it, order.first += order.second)
        *it = order.first;
    }

    // The elements are visited in the order of the master, so this is the
    // inverse of the order above, which differs where the face is turned
    IntVec slave(nodes.size());
    for (size_t i = 0; i < nodes.size(); ++i)
      slave[nodes[i]] = i;
    nodes.swap(slave);
  } else {
    if (lIdx == 1 || lIdx == 2)
      nodes.resize(n2);
    else
      nodes.resize(n1);

    if (orient == 0)
      std::iota(nodes.begin(), nodes.end(), 0);
    else
      std::iota(nodes.rbegin(), nodes.rend(), 0);
  }
}


#ifdef HAS_ZOLTAN
static int getNumElements (void* mesh, int* err)
{
  *err = ZOLTAN_OK;
  return static_cast<const IntMat*>(mesh)->size();
}


static void getElementList (void* mesh, int numGlobalEntries,
                            int, ZOLTAN_ID_PTR gids,
                            ZOLTAN_ID_PTR lids, int,
                            float*, int* err)
{
  const IntMat& neigh = *static_cast<const IntMat*>(mesh);
  std::iota(gids, gids+neigh.size(), 0);
  std::iota(lids, lids+neigh.size(), 0);
  *err = ZOLTAN_OK;
}


static void getNumEdges (void* mesh, int sizeGID, int sizeLID,
                         int numCells, ZOLTAN_ID_PTR globalID,
                         ZOLTAN_ID_PTR localID, int* numEdges, int* err)
{
  const IntMat& neigh = *static_cast<const IntMat*>(mesh);
  int* ne = numEdges;
  for (const IntVec& n : neigh)
    *ne++ = std::accumulate(n.begin(), n.end(), 0,
                            [](const int& a, const int& b)
                            {
                              return b != -1 ? a + 1 : a;
                            });

  *err = ZOLTAN_OK;
}


static void getEdges (void* mesh, int sizeGID, int sizeLID, int numCells,
                      ZOLTAN_ID_PTR globalID, ZOLTAN_ID_PTR localID,
                      int* numEdges, ZOLTAN_ID_PTR nborGID, int* nborProc,
                      int wgtDim, float* egts, int* err)
{
  const IntMat& neigh = *static_cast<const IntMat*>(mesh);

  memset(nborProc, 0, numCells*sizeof(int));
  for (const IntVec& elm : neigh)
    for (int n : elm)
      if (n != -1)
        *nborGID++ = n;

  *err = ZOLTAN_OK;
}


static int getNullElements (void*, int* err)
{
  *err = ZOLTAN_OK;
  return 0;
}


static void getNullList (void*, int,
                         int, ZOLTAN_ID_PTR,
                         ZOLTAN_ID_PTR, int,
                         float*, int* err)
{
  *err = ZOLTAN_OK;
}


static void getNumNullEdges (void*, int, int, int,
                             ZOLTAN_ID_PTR, ZOLTAN_ID_PTR,
                             int*, int* err)
{
  *err = ZOLTAN_OK;
}


static void getNullEdges (void*, int, int, int,
                          ZOLTAN_ID_PTR, ZOLTAN_ID_PTR,
                          int*, ZOLTAN_ID_PTR, int*,
                          int, float*, int* err)
{
  *err = ZOLTAN_OK;
}
#endif


std::vector<std::set<int>>
DomainDecomposition::getSubdomains (int nx, int ny, int nz,
                                    int overlap, size_t block) const
{
  std::vector<IntSet> result(nx*(ny?ny:1)*(nz?nz:1)*getSAM()->getNoPatches());
  size_t d = 0;
  for (const ASMbase* it : *getSAM()) {
    const ASMstruct* pch = dynamic_cast<const ASMstruct*>(it);
    if (!pch)
      break;
    int n1, n2, n3;
    pch->getNoStructElms(n1,n2,n3);
    const IntMat subdomains = calcSubdomains(n1, n2, n3, nx, ny, nz, overlap);
    for (size_t g = 0; g < subdomains.size(); ++g, ++d) {
      for (const int& iEl : subdomains[g]) {
        if (getNoBlocks() == 0) {
          IntVec eqns;
          int el = it->getElmID(iEl+1);
          if (el == 0)
            continue;

          getSAM()->getElmEqns(eqns, el);
          for (int eqn : eqns) {
            if (eqn > 0)
              result[d].insert(eqn);
          }
        } else {
          IntVec nodes;
          getSAM()->getElmNodes(nodes, it->getElmID(iEl+1));
          int basis = blocks[block+1].basis;
          for (const int node : nodes) {
            char type = getSAM()->getNodeType(node);
            if (type == (basis == 1 ? 'D' : 'P'+basis-2) || (type == ' ' && basis < 2)) {
              IntVec eqns;
              getSAM()->getNodeEqns(eqns, node);
              for (int eqn : eqns) {
                if (eqn > 0) {
                  auto geq = blocks[block+1].G2LEQ.find(eqn);
                  result[d].insert(geq->second);
                }
              }
            }
          }
        }
      }
    }
  }

  return result;
}


IntMat
DomainDecomposition::calcSubdomains(size_t nel1, size_t nel2, size_t nel3,
                                    size_t g1, size_t g2, size_t g3,
                                    size_t overlap)
{
  if (nel3 > 0)
    return calcSubdomains3D(nel1, nel2, nel3, g1, g2, g3, overlap);
  else if (nel2 > 0)
    return calcSubdomains2D(nel1, nel2, g1, g2, overlap);
  else
    return calcSubdomains1D(nel1, g1, overlap);
}


IntMat
DomainDecomposition::calcSubdomains1D (size_t nel1, size_t g1, size_t overlap)
{
  IntMat subdomains;

  if (g1 == 1)
  {
    subdomains.resize(1);
    subdomains[0].resize(nel1);
    std::iota(subdomains[0].begin(),subdomains[0].end(),0);
  }
  else
  {
    size_t nel1_sub = floor(double(nel1)/g1 + 1);
    subdomains.resize(g1);
    size_t ofs1 = 0;
    for (size_t gu = 0; gu < g1; ++gu) {
      if (gu == g1 - 1)
        nel1_sub = nel1 - ofs1;
      subdomains[gu].reserve(nel1_sub);
      for (size_t i = 0; i < nel1_sub && ofs1 + i < nel1; ++i)
        subdomains[gu].push_back(ofs1 + i);
      ofs1 += nel1_sub - overlap;
    }
  }

  return subdomains;
}


IntMat
DomainDecomposition::calcSubdomains2D (size_t nel1, size_t nel2,
                                       size_t g1, size_t g2, size_t overlap)
{
  IntMat subdomains;

  if (g1*g2 == 1)
  {
    subdomains.resize(1);
    subdomains[0].resize(nel1*nel2);
    std::iota(subdomains[0].begin(),subdomains[0].end(),0);
  }
  else
  {
    size_t nel2_sub = floor(double(nel2)/g2 + 1);
    subdomains.resize(g1*g2);
    size_t g = 0;
    size_t ofs2 = 0;
    for (size_t gv = 0; gv < g2; ++gv) {
      if (gv == g2 - 1)
        nel2_sub = nel2 - ofs2;
      size_t nel1_sub = floor(double(nel1)/g1 + 1);
      size_t ofs1 = 0;
      for (size_t gu = 0; gu < g1; ++gu, ++g) {
        if (gu == g1 - 1)
          nel1_sub = nel1-ofs1;

        subdomains[g].reserve(nel1_sub*nel2_sub);
        for (size_t j = 0; j < nel2_sub && ofs2 + j < nel2; ++j)
          for (size_t i = 0; i < nel1_sub && ofs1 + i < nel1; ++i)
            subdomains[g].push_back((ofs2+j)*nel1 + ofs1 + i);
        ofs1 += nel1_sub - overlap;
      }
      ofs2 += nel2_sub - overlap;
    }
  }

  return subdomains;
}


IntMat
DomainDecomposition::calcSubdomains3D (size_t nel1, size_t nel2, size_t nel3,
                                       size_t g1, size_t g2, size_t g3,
                                       size_t overlap)
{
  IntMat subdomains;

  if (g1*g2*g3 == 1)
  {
    subdomains.resize(1);
    subdomains[0].resize(nel1*nel2*nel3);
    std::iota(subdomains[0].begin(),subdomains[0].end(),0);
  }
  else
  {
    subdomains.resize(g1*g2*g3);
    size_t g = 0;
    size_t ofs3 = 0;
    size_t nel3_sub = floor(double(nel3)/g3+1);
    for (size_t gw = 0; gw < g3; ++gw) {
      if (gw == g3 - 1)
        nel3_sub = nel3-ofs3;
      size_t ofs2 = 0;
      size_t nel2_sub = floor(double(nel2)/g2+1);
      for (size_t gv = 0; gv < g2; ++gv) {
        if (gv == g2 - 1)
          nel2_sub = nel2-ofs2;
        size_t ofs1 = 0;
        size_t nel1_sub = floor(double(nel1)/g1+1);
        for (size_t gu = 0; gu < g1; ++gu, ++g) {
          if (gu == g1 - 1)
            nel1_sub = nel1-ofs1;
          subdomains[g].reserve(nel1_sub*nel2_sub*nel3_sub);
          for (size_t k = 0; k < nel3_sub && ofs3 + k < nel3; ++k)
            for (size_t j = 0; j < nel2_sub && ofs2 + j < nel2; ++j)
              for (size_t i = 0; i < nel1_sub && ofs1 + i < nel1; ++i)
                subdomains[g].push_back((ofs3 + k)*nel1*nel2 + (ofs2+j)*nel1 + ofs1 + i);
          ofs1 += nel1_sub - overlap;
        }
        ofs2 += nel2_sub - overlap;
      }
      ofs3 += nel3_sub - overlap;
    }
  }

  return subdomains;
}


std::set<int> DomainDecomposition::getTiedBases (const SIMbase& sim,
                                                const ASM::Interface& ifc,
                                                const ASMbase* pch)
{
  if (ifc.basis != 0)
    return utl::getDigits(ifc.basis);

  // The same rule as SIM2D::connectPatches() and SIM3D::connectPatches(),
  // evaluated with the slave index on both sides so that they agree
  std::set<int> bases;
  const IntegrandBase* problem = sim.getProblem();
  for (size_t b = 1; b <= pch->getNoBasis(); ++b)
    if (sharedBasis(pch, ifc.dim, ifc.sidx, b) ||
        (problem && problem->needsTiedBasis(b)))
      bases.insert(b);

  return bases;
}


bool DomainDecomposition::checkTieSigns (const SIMbase& sim) const
{
  for (const ASM::Interface& it : ghostConnections) {
    int pidx = sim.getLocalPatchIndex(it.slave);
    if (pidx < 1)
      pidx = sim.getLocalPatchIndex(it.master);
    if (pidx < 1)
      continue;

    const ASMbase* pch = sim.getPatch(pidx);
    for (int b : getTiedBases(sim, it, pch)) {
      if (!pch->dofsFollowParametrization(b))
        continue;

      bool flip = it.orient != 0; // a reversed edge
      if (it.dim == 2 && pch->getNoParamDim() == 3) {
        const int paired = ASMbase::pairedDirection(it.sidx, it.midx,
                                                    it.orient, b);
        flip = paired != b;
      }
      if (flip) {
        std::cerr <<"\n *** DomainDecomposition::setup: Basis "<< b
                  <<" of P"<< it.slave <<" is tied to P"<< it.master
                  <<" with the opposite sign, or to another parameter,"
                  <<" which the patch-wise partitioning can not express."
                  <<"\n     Use graph partitioning, or orient the"
                  <<" patches alike."<< std::endl;
        return false;
      }
    }
  }

  return true;
}


#ifdef HAVE_MPI
void DomainDecomposition::setupNodeNumbers (const std::set<int>& bases,
                                            IntVec& lNodes,
                                            const ASMbase* pch,
                                            int dim, int lidx,
                                            int thick, int orient)
{
  if (!pch)
    return;

  const ASM2D* pch2D = dynamic_cast<const ASM2D*>(pch);
  const ASM3D* pch3D = dynamic_cast<const ASM3D*>(pch);
  for (const int& it2 : bases)
    if (dim == 0) {
      int node = 0;
      if (pch2D)
        switch (lidx) {
        case 1: node = pch2D->getCorner(-1,-1, it2); break;
        case 2: node = pch2D->getCorner( 1,-1, it2); break;
        case 3: node = pch2D->getCorner(-1, 1, it2); break;
        case 4: node = pch2D->getCorner( 1, 1, it2); break;
        }
      else if (pch3D)
        switch (lidx) {
        case 1: node = pch3D->getCorner(-1,-1,-1, it2); break;
        case 2: node = pch3D->getCorner( 1,-1,-1, it2); break;
        case 3: node = pch3D->getCorner(-1, 1,-1, it2); break;
        case 4: node = pch3D->getCorner( 1, 1,-1, it2); break;
        case 5: node = pch3D->getCorner(-1,-1, 1, it2); break;
        case 6: node = pch3D->getCorner( 1,-1, 1, it2); break;
        case 7: node = pch3D->getCorner(-1, 1, 1, it2); break;
        case 8: node = pch3D->getCorner( 1, 1, 1, it2); break;
        }
      lNodes.push_back(pch->getNodeID(node));
    }
    else if (dim == 1 && pch3D)
      pch->getBoundary1Nodes(lidx, lNodes, it2, orient);
    else
      pch->getBoundaryNodes(lidx, lNodes, it2, thick, orient);
}
#endif


bool DomainDecomposition::calcGlobalNodeNumbers (const ProcessAdm& adm,
                                                 const SIMbase& sim)
{
  minDof = minNode = 1;
  maxDof = sim.getSAM()->getNoDOFs();
  maxNode = sim.getSAM()->getNoNodes();

#ifdef HAVE_MPI
  if (adm.getNoProcs() == 1)
    return true;

  IFEM::cout << "\tEstablishing global node numbers" << std::endl;

  // A failure does not return at once, since this process has to take part
  // in the remaining exchanges for the others not to hang. It is reported to
  // all processes by the caller instead.
  bool ok = true;
  IntVec locLMs, glbLMs;
  for (size_t n = 1; n <= sim.getPatch(1)->getNoNodes(); ++n) {
    if (sim.getPatch(1)->getLMType(n) == 'G')
      locLMs.push_back(n);
  }

  minDof = 1;
  maxDof = sim.getSAM()->getNoDOFs();
  minNode = 1;
  maxNode = sim.getSAM()->getNoNodes();
  if (adm.getProcId() > 0) {
    adm.receive(minNode, adm.getProcId()-1);
    adm.receive(minDof, adm.getProcId()-1);

    int nLMs;
    adm.receive(nLMs, adm.getProcId()-1);
    if (locLMs.size() != (size_t)nLMs) {
      std::cerr <<"\n *** DomainDecomposition::calcGlobalNodeNumbers():"
                <<" Non-matching number of multipliers "
                << nLMs << ", expected " << locLMs.size() << std::endl;
      ok = false;
    }
    glbLMs.resize(nLMs);
    adm.receive(glbLMs, adm.getProcId()-1);

    maxDof  = minDof++;
    maxNode = minNode++;
  }

  MLGN.resize(sim.getSAM()->getNoNodes());
  std::iota(MLGN.begin(), MLGN.end(), minNode);

  std::map<int,int> old2new;
  for (const ASM::Interface& it : ghostConnections) {
    int sidx = sim.getLocalPatchIndex(it.slave);
    if (sidx < 1)
      continue;

    const std::set<int> cbasis = getTiedBases(sim, it, sim.getPatch(sidx));
    IntVec lNodes;

    setupNodeNumbers(cbasis, lNodes, sim.getPatch(sidx),
                     it.dim, it.sidx, it.thick);

    int nRecv;
    adm.receive(nRecv, getPatchOwner(it.master));
    if (nRecv != static_cast<int>(lNodes.size())) {
      std::cerr <<"\n *** DomainDecomposition::calcGlobalNodeNumbers(): "
                <<" Topology error, boundary size "
                << nRecv << ", expected " << lNodes.size() << std::endl;
      ok = false;
    }
    IntVec glbNodes(nRecv);
    adm.receive(glbNodes, getPatchOwner(it.master));
    if (nRecv != static_cast<int>(lNodes.size()))
      continue;

    size_t ofs = 0;
    for (size_t b = 1; b <= sim.getPatch(sidx)->getNoBasis(); ++b) {
      if (cbasis.find(b) != cbasis.end()) {
        OrientIterator iter(sim.getPatch(sidx),
                            it.orient, it.sidx, b, it.dim);
        auto it_n = iter.begin();
        for (size_t i = 0; i < iter.size(); ++i, ++it_n) {
          for (int t = 0; t < it.thick; ++t) {
            int node = MLGN[lNodes[i*it.thick+t+ofs]-1];
            old2new[node] = glbNodes[*it_n*it.thick+t + ofs];
          }
        }
        ofs += iter.size()*it.thick;
      }
    }
  }
  // add multiplier remappings
  for (size_t i = 0; i < locLMs.size() && adm.getProcId() > 0 && ok; ++i)
    old2new[MLGN[sim.getPatch(1)->getNodeID(locLMs[i])-1]] = glbLMs[i];

  // remap ghost nodes
  for (int& it : MLGN)
    utl::renumber(it, old2new, false);

  // remap rest of our nodes
  for (int i = 0; i < sim.getSAM()->getNoNodes() && adm.getProcId() != 0; ++i)
    if (old2new.find(i + minNode) == old2new.end()) {
      std::map<int,int> old2new2;
      old2new2[i + minNode] = ++maxNode;
      const std::pair<int,int> dof = sim.getSAM()->getNodeDOFs(i);
      maxDof += dof.second-dof.first+1;
      for (int& it : MLGN)
        utl::renumber(it, old2new2, false);
    }

  if (adm.getProcId() < adm.getNoProcs()-1) {
    adm.send(maxNode, adm.getProcId()+1);
    adm.send(maxDof, adm.getProcId()+1);
    for (int& it : locLMs)
      it = MLGN[sim.getPatch(1)->getNodeID(it)-1];

    adm.send((int)locLMs.size(), adm.getProcId()+1);
    adm.send(locLMs, adm.getProcId()+1);
  }

  for (const ASM::Interface& it : ghostConnections) {
    int midx = sim.getLocalPatchIndex(it.master);
    if (midx < 1)
      continue;

    IntVec glbNodes;
    setupNodeNumbers(getTiedBases(sim, it, sim.getPatch(midx)), glbNodes,
                     sim.getPatch(midx), it.dim, it.midx, it.thick, it.orient);

    for (size_t i = 0; i < glbNodes.size(); ++i)
      glbNodes[i] = MLGN[glbNodes[i]-1];

    adm.send(int(glbNodes.size()), getPatchOwner(it.slave));
    adm.send(glbNodes, getPatchOwner(it.slave));
  }

  if (!ok)
    return false;
#endif

  return true;
}


#ifdef HAVE_MPI
IntVec
DomainDecomposition::setupEquationNumbers (const SIMbase& sim,
                                           int pidx, int lidx,
                                           const std::set<int>& cbasis,
                                           int dim, int thick, int orient)
{
  IntMat lNodes(sim.getPatch(pidx)->getNoBasis());
  IntVec result;

  for (size_t block = 0; block < blocks.size(); ++block) {
    std::set<int> bases;
    if (block == 0) {
      for (size_t i = 1; i <= sim.getPatch(pidx)->getNoBasis(); ++i)
        bases.insert(i);
    } else
      bases = utl::getDigits(sim.getSolParams()->getBlock(block-1).basis);

    for (const int& basis : bases) {
      if (cbasis.find(basis) == cbasis.end())
        continue;

      if (lNodes[basis-1].empty())
        setupNodeNumbers({basis}, lNodes[basis-1], sim.getPatch(pidx),
                         dim, lidx, thick, orient);

      std::set<int> components;
      if (block == 0 || sim.getSolParams()->getBlock(block-1).comps == 0) {
        for (size_t i = 1; i <= sim.getPatch(pidx)->getNoFields(basis); ++i)
          components.insert(i);
      } else
        components = utl::getDigits(sim.getSolParams()->getBlock(block-1).comps);

      for (size_t i = 0; i < lNodes[basis-1].size(); ++i) {
        int node = lNodes[basis-1][i];
        for (const int& dof : components) {
          int eq = sim.getSAM()->getEquation(node, dof);
          if (eq > 0) {
            if (block == 0)
              result.push_back(this->getGlobalEq(eq));
            else
              result.push_back(this->getGlobalEq(blocks[block].G2LEQ[eq], block));
          } else
            result.push_back(0);
        }
      }
    }
  }

  return result;
}
#endif


bool DomainDecomposition::calcGlobalEqNumbers (const ProcessAdm& adm,
                                               const SIMbase& sim)
{
  // defaults in serial and non-parallel runs with MPI enabled builds.
  blocks[0].minEq = 1;
  blocks[0].maxEq = sim.getSAM()->getNoEquations();
  for (size_t i = 1; i < blocks.size(); ++i) {
    blocks[i].minEq = 1;
    blocks[i].maxEq = blocks[i].localEqs.size();
    blocks[i].nGlbEqs = blocks[i].localEqs.size();
  }

#ifdef HAVE_MPI
  if (adm.getNoProcs() == 1)
    return true;

  IFEM::cout << "\tEstablishing global equation numbers" << std::endl;

  // A failure does not return at once, as in calcGlobalNodeNumbers()
  bool ok = true;

  IntVec locLMs;
  for (size_t n = 1; n <= sim.getPatch(1)->getNoNodes(); ++n) {
    if (sim.getPatch(1)->getLMType(n) == 'G')
      locLMs.push_back(n);
  }
  IntVec glbLMs;
  IntVec blkLMs;
  IntVec nEqs(blocks.size());
  if (adm.getProcId() > 0) {
    adm.receive(nEqs, adm.getProcId()-1);
    int nLMs;
    adm.receive(nLMs, adm.getProcId()-1);

    if (locLMs.size() != (size_t)nLMs) {
      std::cerr <<"\n *** DomainDecomposition::calcGlobalEqNumbers():"
                <<" Non-matching number of multipliers "
                << nLMs << ", expected " << locLMs.size() << std::endl;
      ok = false;
    }

    glbLMs.resize(nLMs);
    adm.receive(glbLMs, adm.getProcId()-1);
    // HACK: multipliers always in second block
    if (blocks.size() > 1) {
      blkLMs.resize(nLMs);
      adm.receive(blkLMs, adm.getProcId()-1);
    }
  }

  for (size_t block = 0; block < blocks.size(); ++block) {
    size_t size = block == 0 ? sim.getSAM()->getNoEquations() :
                               blocks[block].localEqs.size();
    blocks[block].MLGEQ.resize(size);
    std::iota(blocks[block].MLGEQ.begin(),
              blocks[block].MLGEQ.end(), nEqs[block]+1);
    if (adm.getProcId() > 0) {
      blocks[block].minEq = nEqs[block]+1;
      blocks[block].maxEq = nEqs[block];
    } else {
      blocks[block].minEq = 1;
      blocks[block].maxEq = size;
    }
  }

  std::vector<std::map<int,int>> old2new(blocks.size());
  std::vector<std::vector<bool>> o2nu(blocks.size()); // flat vector cache
  for (size_t block = 0; block < o2nu.size(); ++block)
    if (block == 0)
      o2nu[block].resize(sim.getSAM()->getNoEquations(), false);
    else
      o2nu[block].resize(adm.dd.getBlockEqs(block-1).size(), false);


  size_t n = 0;
  auto blockIt = blkLMs.begin();
  for (const int it : glbLMs) {
    if (!ok)
      break;

    int seq = sim.getSAM()->getEquation(sim.getPatch(1)->getNodeID(locLMs[n++]), 1);
    int leq = this->getGlobalEq(seq);
    old2new[0][leq] = it;
    o2nu[0][leq-nEqs[0]-1] = true;
    if (blocks.size() > 2 && !blkLMs.empty()) {
      int lleq = this->getGlobalEq(blocks[2].G2LEQ[seq], 2);
      old2new[2][lleq] = *blockIt;
      o2nu[2][lleq-nEqs[2]-1] = true;
      ++blockIt;
    }
  }

  for (const ASM::Interface& it : ghostConnections) {
    int sidx = sim.getLocalPatchIndex(it.slave);
    if (sidx < 1)
      continue;

    const std::set<int> cbasis = getTiedBases(sim, it, sim.getPatch(sidx));
    IntVec locEqs = setupEquationNumbers(sim, sidx, it.sidx,
                                         cbasis, it.dim, it.thick);

    int nRecv;
    adm.receive(nRecv, getPatchOwner(it.master));
    if (nRecv != (int)locEqs.size()) {
      std::cerr <<"\n *** DomainDecomposition::calcGlobalEqNumbers():"
                <<" Topology error, number of equations "
                << nRecv << ", expected " << locEqs.size() << std::endl;
      ok = false;
    }

    IntVec glbEqs(nRecv);
    adm.receive(glbEqs, getPatchOwner(it.master));
    if (nRecv != static_cast<int>(locEqs.size()))
      continue;

    size_t ofs = 0;
    for (size_t block = 0; block < blocks.size(); ++block) {
      std::set<int> bases;
      if (block == 0) {
        for (size_t i = 1; i <= sim.getPatch(sidx)->getNoBasis(); ++i)
          bases.insert(i);
      } else
        bases = utl::getDigits(sim.getSolParams()->getBlock(block-1).basis);

      for (const int& basis : bases) {
        if (cbasis.find(basis) == cbasis.end())
          continue;

        std::set<int> components;
        if (block == 0 || sim.getSolParams()->getBlock(block-1).comps == 0) {
          for (size_t i = 1; i <= sim.getPatch(sidx)->getNoFields(basis); ++i)
            components.insert(i);
        } else
          components = utl::getDigits(sim.getSolParams()->getBlock(block-1).comps);

        OrientIterator iter(sim.getPatch(sidx), it.orient, it.sidx, basis, it.dim);
        auto it_n = iter.begin();
        int nodeDofs = components.size();
        for (size_t i = 0; i < iter.size(); ++i, ++it_n) {
          for (int t = 0; t < it.thick; ++t) {
            for (size_t comp = 0; comp < components.size(); ++comp) {
              int leq = locEqs[ofs+(i*it.thick+t)*nodeDofs+comp];
              int geq = glbEqs[ofs+(*it_n*it.thick+t)*nodeDofs+comp];
              if ((leq < 1 && geq > 0) || (leq > 0 && geq < 1)) {
                std::cerr <<"\n *** DomainDecomposition::calcGlobalEqNumbers(): "
                          << "Topology error on process " << adm.getProcId()
                          << ", dof constraint mismatch "
                          << "local: " << leq << " global " << geq << std::endl;
                ok = false;
                continue;
              }

              if (leq < 1)
                continue;

              old2new[block][leq] = geq;
              o2nu[block][leq-nEqs[block]-1] = true;
            }
          }
        }
        ofs += iter.size()*nodeDofs*it.thick;
      }
    }
  }

  for (size_t block = 0; block < blocks.size() && adm.getProcId() > 0; ++block) {
    // remap ghost equations
    for (int& it : blocks[block].MLGEQ)
      utl::renumber(it, old2new[block], false);

    // remap the rest of our equations
    size_t size = block == 0 ? sim.getSAM()->getNoEquations() :
                               blocks[block].localEqs.size();
    std::map<int,int> old2new2;
    for (size_t i = 1; i <= size; ++i) {
      if (!o2nu[block][i-1])
        old2new2[i + nEqs[block]] = ++blocks[block].maxEq;
    }
    for (int& it : blocks[block].MLGEQ)
      utl::renumber(it, old2new2, false);
  }

  if (adm.getProcId() < adm.getNoProcs()-1) {
    IntVec maxEqs;
    for (auto& it : blocks)
      maxEqs.push_back(it.maxEq);

    adm.send(maxEqs, adm.getProcId()+1);

    IntVec LM;
    size_t nMult = 0;
    for (int node : locLMs) {
      // TODO: > 1 dof for multipliers
      int eq = sim.getSAM()->getEquation(sim.getPatch(1)->getNodeID(node), 1);
      if (eq > 0)
        LM.push_back(this->getGlobalEq(eq)), ++nMult;
    }

    adm.send((int)LM.size(), adm.getProcId()+1);
    adm.send(LM, adm.getProcId()+1);

    // HACK: multipliers always in second block
    LM.clear();
    if (blocks.size() > 1) {
      for (size_t i = 0; i < nMult; ++i)
        LM.push_back(this->getGlobalEq(blocks[2].MLGEQ.size()-nMult+i+1, 2));
      adm.send(LM, adm.getProcId()+1);
    }
  }

  for (const ASM::Interface& it : ghostConnections) {
    int midx = sim.getLocalPatchIndex(it.master);
    if (midx < 1)
      continue;

    const std::set<int> cbasis = getTiedBases(sim, it, sim.getPatch(midx));
    IntVec glbEqs = setupEquationNumbers(sim, midx, it.midx,
                                         cbasis, it.dim, it.thick, it.orient);
    adm.send(int(glbEqs.size()), getPatchOwner(it.slave));
    adm.send(glbEqs, getPatchOwner(it.slave));
  }

  if (!ok)
    return false;
#endif

  return true;
}


template<class Callback>
bool DomainDecomposition::calcGlobalEqNumbersPart (const ProcessAdm& adm,
                                                   const Callback& cb)
{
#ifdef HAVE_MPI
  for (size_t b = 0; b < blocks.size(); ++b) {
    blocks[b].MLGEQ.clear();
    blocks[b].MLGEQ.resize(cb.getNoEquations(), 0); // zero is not numbered

    blocks[b].minEq = 1;
    blocks[b].maxEq = 0;

    if (adm.getProcId() != 0) {
      adm.receive(blocks[b].MLGEQ, adm.getProcId()-1);
      adm.receive(blocks[b].minEq, adm.getProcId()-1);
      blocks[b].maxEq = blocks[b].minEq;
      ++blocks[b].minEq;
    }
  }

  for (size_t i = 0; i < myElms.size(); ++i) {
    IntVec meen;
    cb.getElmEqns(meen, myElms[i]+1);
    for (int eq : meen) {
      for (size_t b = 0; b < blocks.size(); ++b) {
        int beq = eq;
        if (b > 0 && blocks[b].localEqs.find(eq) == blocks[b].localEqs.end())
          beq = 0;
        if (beq > 0 && blocks[b].MLGEQ[beq-1] == 0)
          blocks[b].MLGEQ[beq-1] = ++blocks[b].maxEq;
      }
    }
  }

  for (size_t b = 0; b < blocks.size(); ++b) {
    if (adm.getProcId() < adm.getNoProcs()-1) {
      adm.send(blocks[b].MLGEQ, adm.getProcId()+1);
      adm.send(blocks[b].maxEq, adm.getProcId()+1);
    }
  }

  for (size_t b = 0; b < blocks.size(); ++b) {
    MPI_Bcast(blocks[b].MLGEQ.data(), blocks[b].MLGEQ.size(), MPI_INT,
              adm.getNoProcs()-1, *adm.getCommunicator());
  }
  for (size_t i = 0; i < blocks[0].MLGEQ.size(); ++i)
    if (blocks[0].MLGEQ[i] != 0)
      blocks[0].G2LEQ[blocks[0].MLGEQ[i]] = i+1;
#endif

  return true;
}


int DomainDecomposition::getGlobalEq (int lEq, size_t idx) const
{
  if (lEq < 1 || idx >= blocks.size())
    return 0;

  if (blocks[0].MLGEQ.empty()) { // serial
    if (lEq > blocks[idx].maxEq)
      return 0;

    return lEq;
  }

  if (blocks[idx].MLGEQ.empty() || lEq > (int)blocks[idx].MLGEQ.size())
    return 0;

  return blocks[idx].MLGEQ[lEq-1];
}


bool DomainDecomposition::sanityCheckCorners (const SIMbase& sim)
{
#ifdef HAVE_MPI
  const ProcessAdm& adm = sim.getProcessAdm();
  if (!adm.isParallel())
    return true;

  IntVec sizes(adm.getNoProcs());
  for (int i = 1; i <= sim.getNoPatches(); ++i)
    sizes[adm.dd.getPatchOwner(i)] += 5*sim.getPatch(1)->getNoBasis() *
                                      pow(2,sim.getNoSpaceDim());

  IntVec displ(adm.getNoProcs());
  for (int i = 1; i < adm.getNoProcs(); ++i)
    displ[i] = displ[i-1] + sizes[i-1];

  RealArray loc_data;
  for (int i = 1; i <= sim.getNoPatches(); ++i) {
    int pIdx;
    if ((pIdx=sim.getLocalPatchIndex(i)) > 0) {
      const ASM2D* pch2D = nullptr;
      if (sim.getNoSpaceDim() == 2)
        pch2D = dynamic_cast<const ASM2D*>(sim.getPatch(pIdx));
      const ASM3D* pch3D = nullptr;
      if (sim.getNoSpaceDim() == 3)
        pch3D = dynamic_cast<const ASM3D*>(sim.getPatch(pIdx));
      if (pch2D || pch3D) {
        for (size_t c = 0; c < pow(2,sim.getPatch(pIdx)->getNoSpaceDim()); ++c) {
          for (size_t b = 1; b <= sim.getPatch(pIdx)->getNoBasis(); ++b) {
            int node = 0;
            if (pch2D)
              node = pch2D->getCorner((c == 1 || c == 3) ? 1 : -1,
                                                 c >= 2  ? 1 : -1, b);
            else if (pch3D)
              node = pch3D->getCorner((c == 1 || c == 3 || c == 5 || c == 7) ? 1 : -1,
                                      (c == 2 || c == 3 || c == 6 || c == 7) ? 1 : -1,
                                                                     c >= 4  ? 1 : -1, b);

            // a basis which is not shared by all the patches meeting at
            // the vertex is flagged by a negative index, and not checked
            const IntegrandBase* problem = sim.getProblem();
            const bool tied = sharedBasis(sim.getPatch(pIdx),0,c+1,b) ||
                              (problem && problem->needsTiedBasis(b));
            Vec3 pos = sim.getPatch(pIdx)->getCoord(node);
            loc_data.push_back(pos[0]);
            loc_data.push_back(pos[1]);
            loc_data.push_back(pos[2]);
            loc_data.push_back(tied ? b : -static_cast<double>(b));
            loc_data.push_back(adm.dd.getMLGN()[sim.getPatch(pIdx)->getNodeID(node)-1]);
          }
        }
      }
    }
  }

  RealArray glob_data(displ.back()+sizes.back());
  MPI_Allgatherv(loc_data.data(), loc_data.size(), MPI_DOUBLE,
                 glob_data.data(), sizes.data(), displ.data(), MPI_DOUBLE,
                 *adm.getCommunicator());

  // unpack data
  std::vector<std::array<double,5>> corners;
  for (size_t i = 0; i < glob_data.size(); i += 5)
    corners.push_back({glob_data[i], glob_data[i+1],
                        glob_data[i+2], glob_data[i+3], glob_data[i+4]});

  for (const std::array<double,5>& c : corners) {
    auto fail = std::find_if(corners.begin(), corners.end(),
                            [c](const std::array<double,5>& C)
                            {
                              return c[3] > 0.0 &&
                                     std::fabs(C[0]-c[0]) < 1e-6 &&
                                     std::fabs(C[1]-c[1]) < 1e-6 &&
                                     std::fabs(C[2]-c[2]) < 1e-6 &&
                                    (int)c[3] == (int)C[3] &&
                                    (int)c[4] != (int)C[4];
                            });
    if (fail != corners.end()) {
      std::cerr << "** DomainDecomposition::setup ** Corner node " << (int)c[4]
                << " with coordinates (" << c[0] << "," << c[1] << "," << c[2] << ")"
                << " found with different global ID " << (int)(*fail)[4]
                << " for basis " << (int)c[3] << "."
                << " You have to add vertex / edge connections." << std::endl;
      return false;
    }
  }
#endif

  return true;
}


bool DomainDecomposition::setup (const ProcessAdm& adm, const SIMbase& sim)
{
#ifdef HAVE_MPI
  if (adm.isParallel())
    IFEM::cout << "Establishing domain decomposition" << std::endl;

#if SP_DEBUG > 1
  IFEM::cout << "  Ghost connections:\n";
  for (const ASM::Interface& it : ghostConnections) {
    IFEM::cout << "    Interface: master/idx=" << it.master << "/" << it.midx <<
                  ", slave/idx=" << it.slave << "/" << it.sidx <<
                  ", orient=" << it.orient << ", dim=" << it.dim <<
                  ", basis=" << it.basis << std::endl;
  }
#endif
#endif

  if (ghostConnections.empty() && adm.getNoProcs() > 1) {
    if (!this->graphPartition(adm, sim.getElmConnectivities()))
      return false;
  }

  sam = dynamic_cast<const SAMpatch*>(sim.getSAM());

  int ok = 1;
#ifdef HAVE_MPI
  int lok = ok;
#endif
  if (myElms.empty()) {
    // All processes have to give up together, or the others hang
    int tiesOk = this->checkTieSigns(sim);
#ifdef HAVE_MPI
    if (adm.isParallel())
      MPI_Allreduce(MPI_IN_PLACE, &tiesOk, 1, MPI_INT, MPI_MIN,
                    *adm.getCommunicator());
#endif
    if (!tiesOk)
      return false;

    // Establish global node numbers
    if (!calcGlobalNodeNumbers(adm, sim))
      ok = 0;

    // sanity check the established domain decomposition
    if (getMinNode() > getMaxNode()) {
      std::cerr << "**DomainDecomposition::setup ** Process "
                << adm.getProcId() << " owns no nodes." << std::endl;
      ok = 0;
    }

#ifdef HAVE_MPI
    lok = ok;
    MPI_Allreduce(&lok, &ok, 1, MPI_INT, MPI_SUM, *adm.getCommunicator());
#endif

    if (ok < adm.getNoProcs())
      return false;

    // sanity check all corners of the patches
    if (!sanityCheckCorners(sim))
      return false;

#ifdef HAVE_MPI
    ok = 1;
#endif
  }
  else // create thread groups from element list
    for (ASMbase* pch : sim.getFEModel())
      pch->generateThreadGroupsFromElms(myElms);

  // Establish local equation mappings for each block.
  if (sim.getSolParams() && sim.getSolParams()->getNoBlocks() > 1) {
    const LinSolParams& solParams = *sim.getSolParams();
    blocks.clear();
    blocks.resize(solParams.getNoBlocks()+1);

    // Find local equations for each block
    for (size_t i = 0; i < solParams.getNoBlocks(); ++i) {
      // grab DOFs of given type(s)
      blocks[i+1].basis = solParams.getBlock(i).basis;
      blocks[i+1].components = solParams.getBlock(i).comps;
      char dofType = blocks[i+1].basis == 1 ? 'D' : 'P'+blocks[i+1].basis-2;
      if (solParams.getBlock(i).comps != 0) {
        std::set<int> comps = utl::getDigits(solParams.getBlock(i).comps);
        for (const int c : comps) {
          std::set<int> tmp = sam->getEquations(dofType, c);
          blocks[i+1].localEqs.insert(tmp.begin(), tmp.end());
        }
      } else {
        std::set<int> bases = utl::getDigits(blocks[i+1].basis);
        for (const int b : bases) {
          int cb = b;
          dofType = cb == 1 ? 'D' : 'P'+cb-2;
          std::set<int> tmp = adm.dd.getSAM()->getEquations(dofType);
          blocks[i+1].localEqs.insert(tmp.begin(), tmp.end());
        }
      }

      // HACK: multipliers always in second block
      // Correct thing to do for average pressure constraint in Stokes.
      if (i == 1) {
        for (size_t n = 1; n <= sim.getPatch(1)->getNoNodes(); ++n) {
          if (sim.getPatch(1)->isLMn(n) && sim.getPatch(1)->getLMType(n) == 'G') {
            int lEq = sam->getEquation(sim.getPatch(1)->getNodeID(n), 1);
            if (lEq > 0)
              blocks[i+1].localEqs.insert(lEq);
          }
        }
      }

      size_t idx = 1;
      for (const int it : blocks[i+1].localEqs)
        blocks[i+1].G2LEQ[it] = idx++;
      IFEM::cout << "  Block " << i+1 << "             " << blocks[i+1].localEqs.size() << std::endl;
    }
  }

  // Establish global equation numbers for all blocks.
  if (!myElms.empty()) {
    if (!calcGlobalEqNumbersPart(adm, *sim.getSAM()))
      return false;
  } else if (!calcGlobalEqNumbers(adm, sim))
#ifdef HAVE_MPI
    ok = 0;
#else
    return false;
#endif

#ifdef HAVE_MPI
  if (!adm.isParallel())
    return true;

  IntVec nEqs(blocks.size());
  if (adm.getProcId() == adm.getNoProcs()-1)
    for (size_t i = 0; i < blocks.size(); ++i)
      nEqs[i] = getMaxEq(i);

  MPI_Bcast(&nEqs[0], nEqs.size(), MPI_INT, adm.getNoProcs()-1,
            *adm.getCommunicator());

  for (size_t i = 0; i < blocks.size(); ++i)
    blocks[i].nGlbEqs = nEqs[i];

  IFEM::cout << "\n >>> Domain decomposition summary <<<"
             << "\nNumber of domains     " << adm.getNoProcs();
  IFEM::cout << "\nNumber of equations   " << nEqs[0] << " (" << getMaxEq()-getMinEq()+1 << " on process)";
  for (size_t i = 1; i < blocks.size(); ++i)
    IFEM::cout << "\n  Block " << i << "             " << nEqs[i]  << " (" << getMaxEq(i)-getMinEq(i)+1 << " on process)";
  IFEM::cout << std::endl;

  // sanity check the established domain decomposition
  for (size_t i = 0; i < blocks.size(); ++i) {
    if (getMinEq(i) > getMaxEq(i)) {
      std::cerr << "Process " << adm.getProcId() << " owns no equations";
      if (i > 0)
        std::cerr << " in block " << i;
      std::cerr << "." << std::endl;

      ok = 0;
    }
  }

  lok = ok;
  MPI_Allreduce(&lok, &ok, 1, MPI_INT, MPI_SUM, *adm.getCommunicator());

  if (ok < adm.getNoProcs())
    return false;
#endif

  return true;
}


namespace {

//! \brief Wrapper class used to perform partitioning of a matrix without a SAM.
class SAMCB
{
public:
  //! \brief Constructor.
  //! \param meqn Matrix of element equations
  explicit SAMCB(const IntMat& meqn) : m_meqn(meqn) {}

  //! \brief Returns the maximum number of equations.
  size_t getNoEquations() const
  {
    return std::accumulate(m_meqn.begin(), m_meqn.end(), 0,
                          [](const int acc, const IntVec& meen)
                          {
                            const int max = *std::max_element(meen.begin(), meen.end());
                            return std::max(acc, max);
                          }) + 1;
  }

  //! \brief Finds the matrix of equation numbers for an element.
  //! \param[out] meen Matrix of element equation numbers
  //! \param[in] iel Identifier for the element to get the equation numbers for
  //! \param[in] nedof Number of degrees of freedom in the element
  //! (used for internal consistency checking, unless zero)
  bool getElmEqns(IntVec& meen, int iel, size_t = 0) const
  {
    meen.resize(m_meqn[iel-1].size());
    std::transform(m_meqn[iel-1].begin(), m_meqn[iel-1].end(), meen.begin(),
                   [](const int i) { return i + 1; });
    return true;
  }

private:
  const IntMat& m_meqn; //!< Matrix of element equation numbers
};

}


bool DomainDecomposition::setup (const ProcessAdm& adm,
                                 const IntMat& neighs,
                                 const IntMat& meqn)
{
  if (!this->graphPartition(adm, neighs))
    return false;

  calcGlobalEqNumbersPart(adm, SAMCB(meqn));

#ifdef HAVE_MPI
  if (!adm.isParallel())
    return true;

  IntVec nEqs(blocks.size());
  if (adm.getProcId() == adm.getNoProcs()-1)
    for (size_t i = 0; i < blocks.size(); ++i)
      nEqs[i] = getMaxEq(i);

  MPI_Bcast(&nEqs[0], nEqs.size(), MPI_INT, adm.getNoProcs()-1,
            *adm.getCommunicator());

  for (size_t i = 0; i < blocks.size(); ++i)
    blocks[i].nGlbEqs = nEqs[i];

  IFEM::cout << "\n >>> Domain decomposition summary <<<"
             << "\nNumber of domains     " << adm.getNoProcs();
  IFEM::cout << "\nNumber of equations   " << nEqs[0] << " (" << getMaxEq()-getMinEq()+1 << " on process)";
  for (size_t i = 1; i < blocks.size(); ++i)
    IFEM::cout << "\n  Block " << i << "             " << nEqs[i]  << " (" << getMaxEq(i)-getMinEq(i)+1 << " on process)";
  IFEM::cout << std::endl;
#endif

  return true;
}


void DomainDecomposition::setup (const int neq)
{
  blocks[0].minEq = 1;
  blocks[0].maxEq = neq;
}


int DomainDecomposition::getPatchOwner (size_t p) const
{
  auto it = patchOwner.find(p);
  if (it == patchOwner.end())
    return -1;

  return it->second;
}


bool DomainDecomposition::graphPartition (const ProcessAdm& adm,
                                          const IntMat& neigh)
{
  if (!myElms.empty())
    return true; // Use existing partitioning

#ifdef HAS_ZOLTAN
  PROFILE1("Mesh partitioning");
  static bool inited = false;
  if (!inited)
  {
    float ver;
    Zoltan_Initialize(0, nullptr, &ver);
    inited = true;
  }
  struct Zoltan_Struct* zz = Zoltan_Create(*adm.getCommunicator());
  if (adm.getProcId() == 0) {
    void* ctx = const_cast<void*>(reinterpret_cast<const void*>(&neigh));
    Zoltan_Set_Num_Obj_Fn(zz, getNumElements, ctx);
    Zoltan_Set_Obj_List_Fn(zz, getElementList, ctx);
    Zoltan_Set_Num_Edges_Multi_Fn(zz, getNumEdges, ctx);
    Zoltan_Set_Edge_List_Multi_Fn(zz, getEdges, ctx);
  } else {
    Zoltan_Set_Num_Obj_Fn(zz, getNullElements, nullptr);
    Zoltan_Set_Obj_List_Fn(zz, getNullList, nullptr);
    Zoltan_Set_Num_Edges_Multi_Fn(zz, getNumNullEdges, nullptr);
    Zoltan_Set_Edge_List_Multi_Fn(zz, getNullEdges, nullptr);
  }

  Zoltan_Set_Param(zz, "DEBUG_LEVEL", "0");
  Zoltan_Set_Param(zz, "LB_METHOD", "GRAPH");
  Zoltan_Set_Param(zz, "GRAPH_PACKAGE", "Scotch");
  Zoltan_Set_Param(zz, "LB_APPROACH", "PARTITION");
  Zoltan_Set_Param(zz, "NUM_GID_ENTRIES", "1");
  Zoltan_Set_Param(zz, "NUM_LID_ENTRIES", "1");
  Zoltan_Set_Param(zz, "RETURN_LISTS", "ALL");
  Zoltan_Set_Param(zz, "CHECK_GRAPH", "2");
  Zoltan_Set_Param(zz,"EDGE_WEIGHT_DIM","0");
  Zoltan_Set_Param(zz, "OBJ_WEIGHT_DIM", "0");
  Zoltan_Set_Param(zz, "PHG_EDGE_SIZE_THRESHOLD", ".35");  /* 0-remove all, 1-remove none */
  int changes, numGidEntries, numLidEntries, numImport, numExport;
  ZOLTAN_ID_PTR importGlobalGids, importLocalGids, exportGlobalGids, exportLocalGids;
  int* importProcs, *importToPart, *exportProcs, *exportToPart;
  Zoltan_LB_Partition(zz, /* input (all remaining fields are output) */
                      &changes,        /* 1 if partitioning was changed, 0 otherwise */
                      &numGidEntries,  /* Number of integers used for a global ID */
                      &numLidEntries,  /* Number of integers used for a local ID */
                      &numImport,      /* Number of vertices to be sent to me */
                      &importGlobalGids,  /* Global IDs of vertices to be sent to me */
                      &importLocalGids,   /* Local IDs of vertices to be sent to me */
                      &importProcs,    /* Process rank for source of each incoming vertex */
                      &importToPart,   /* New partition for each incoming vertex */
                      &numExport,      /* Number of vertices I must send to other processes*/
                      &exportGlobalGids,  /* Global IDs of the vertices I must send */
                      &exportLocalGids,   /* Local IDs of the vertices I must send */
                      &exportProcs,    /* Process to which I send each of the vertices */
                      &exportToPart);  /* Partition to which each vertex will belong */

  if (adm.getProcId() == 0) {
    std::vector<bool> offProc(neigh.size(), false);
    for (int i = 0; i < numExport; ++i) {
      int gid = exportGlobalGids[i];
      offProc[gid] = true;
    }
    myElms.reserve(numExport);
    for (size_t i = 0; i < neigh.size(); ++i)
      if (!offProc[i])
        myElms.push_back(i);
  }
  else {
    myElms.resize(numImport);
    std::copy(importGlobalGids, importGlobalGids+numImport, myElms.begin());
  }

  if (!savePart.empty()) {
    MPI_File f;
    MPI_File_open(*adm.getCommunicator(),savePart.c_str(),
                  MPI_MODE_WRONLY|MPI_MODE_CREATE,MPI_INFO_NULL,&f);
    MPI_File_seek_shared(f, adm.getNoProcs()*sizeof(int), MPI_SEEK_SET);
    MPI_File_write_ordered(f, myElms.data(), myElms.size(), MPI_INT, MPI_STATUS_IGNORE);
    MPI_File_seek_shared(f, 0, MPI_SEEK_SET);
    int size = myElms.size();
    MPI_File_write_ordered(f, &size, 1, MPI_INT, MPI_STATUS_IGNORE);
    MPI_File_close(&f);
  }
  Zoltan_LB_Free_Part(&importGlobalGids, &importLocalGids, &importProcs, &importToPart);
  Zoltan_LB_Free_Part(&exportGlobalGids, &exportLocalGids, &exportProcs, &exportToPart);
  Zoltan_Destroy(&zz);
#else
  std::cerr << "*** DomainDecompositon::graphPartition: Compiled without Zoltan support. No partitioning available." << std::endl;
  return false;
#endif

  if (myElms.empty())
    return false;

  IFEM::cout <<"\nGraph partitioning: "<< myElms.size()
             <<" elements in partition."<< std::endl;
  return true;
}


void DomainDecomposition::clear ()
{
  patchOwner.clear();
  myElms.clear();
  blocks.clear();
  blocks.resize(1);
  MLGN.clear();
  sam = nullptr;
}
