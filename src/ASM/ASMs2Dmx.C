// $Id$
//==============================================================================
//!
//! \file ASMs2Dmx.C
//!
//! \date Oct 18 2010
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Driver for assembly of structured 2D spline mixed FE models.
//!
//==============================================================================

#include "GoTools/geometry/ObjectHeader.h"
#include "GoTools/geometry/SplineSurface.h"

#include "ASMs2Dmx.h"
#include "TimeDomain.h"
#include "FiniteElement.h"
#include "GlobalIntegral.h"
#include "LocalIntegral.h"
#include "IntegrandBase.h"
#include "CoordinateMapping.h"
#include "GaussQuadrature.h"
#include "SplineUtils.h"
#include "Utilities.h"
#include "Point.h"
#include "Profiler.h"
#include <array>
#include <cstdlib>
#include <numeric>
#include <utility>
#include <exception>


ASMs2Dmx::ASMs2Dmx (unsigned char n_s, const CharVec& n_f)
  : ASMs2D(n_s,std::accumulate(n_f.begin(),n_f.end(),0)), ASMmxBase(n_f)
{
}


ASMs2Dmx::ASMs2Dmx (const ASMs2Dmx& patch, const CharVec& n_f)
  : ASMs2D(patch,std::accumulate(n_f.begin(),n_f.end(),0)), ASMmxBase(n_f),
    m_basis(patch.m_basis)
{
  nb = patch.nb;
}


const Go::SplineSurface* ASMs2Dmx::getBasis (int basis) const
{
  if (basis < 1)
    return this->ASMs2D::getBasis(basis);

  if (basis > static_cast<int>(m_basis.size()))
    return nullptr;

  return m_basis[basis-1].get();
}


Go::SplineSurface* ASMs2Dmx::getBasis (int basis)
{
  return const_cast<Go::SplineSurface*>(std::as_const(*this).getBasis(basis));
}


Go::SplineCurve* ASMs2Dmx::getBoundary (int dir, int basis)
{
  if (dir < -2 || dir == 0 || dir > 2)
    return nullptr;
  else if (basis < 1 || basis > (int)m_basis.size())
    return nullptr;

  int iedge = dir > 0 ? dir : 3*dir+6;
  if (basis > 1)
    return m_basis[basis-1]->edgeCurve(iedge);
  else if (!bou[iedge])
    // Store the pointer to the first basis' edge in bou, to avoid memory leak
    // since it is dynamically allocated (will be deallocated by parent class).
    // If invoked with basis > 1 (less likely), we still leak though..
    bou[iedge] = m_basis.front()->edgeCurve(iedge);

  return bou[iedge];
}


bool ASMs2Dmx::readBasis (std::istream& is, size_t basis)
{
  if (basis < 1 || basis > nfx.size())
    return false;

  if (m_basis.empty())
  {
    m_basis.resize(nfx.size());
    nb.resize(nfx.size(), 0);
  }

  try
  {
    Go::ObjectHeader head;
    m_basis[--basis] = std::make_shared<Go::SplineSurface>();
    is >> head >> *m_basis[basis];
  }
  catch (const std::exception& e)
  {
    std::cerr <<" *** ASMs2Dmx::readBasis: Failure reading splines data ("
              << e.what() <<")."<< std::endl;
    m_basis[basis].reset();
    return false;
  }

  nb[basis] = m_basis[basis]->numCoefs_u() * m_basis[basis]->numCoefs_v();

  return true;
}


void ASMs2Dmx::clear (bool retainGeometry)
{
  // these are managed by shared ptrs, make sure base class do not delete them.
  if (!this->separateProjectionBasis())
    projB = nullptr;
  geomB = surf = nullptr;

  // Erase the solution field bases
  for (auto& it : m_basis)
    it.reset();

  // Erase the FE data and the geometry basis
  this->ASMs2D::clear(retainGeometry);
}


size_t ASMs2Dmx::getNoNodes (int basis) const
{
  if (basis < 1 || basis > (int)nb.size())
    return this->ASMbase::getNoNodes(basis);

  return nb[basis-1];
}


unsigned char ASMs2Dmx::getNoFields (int basis) const
{
  return basis < 1 || basis > (int)nfx.size() ? nf : nfx[basis-1];
}


unsigned char ASMs2Dmx::getNodalDOFs (size_t inod) const
{
  if (this->isLMn(inod))
    return nLag;

  size_t nbc = 0;
  for (size_t i = 0; i < nb.size(); i++)
    if (inod <= (nbc += nb[i]))
      return nfx[i];

  return nfx.front();
}


char ASMs2Dmx::getNodeType (size_t inod) const
{
  if (this->isLMn(inod))
    return 'L';

  size_t nbc = nb.front();
  if (inod <= nbc)
    return 'D';
  else for (size_t i = 1; i < nb.size(); i++)
    if (inod <= (nbc += nb[i]))
      return 'O'+i;

  return 'X';
}


void ASMs2Dmx::initMADOF (const int* sysMadof)
{
  this->initMx(MLGN,sysMadof);
}


void ASMs2Dmx::extractNodeVec (const RealArray& globRes, RealArray& nodeVec,
                               unsigned char, int basis) const
{
  this->extractNodeVecMx(globRes,nodeVec,basis);
}


bool ASMs2Dmx::injectNodeVec (const RealArray& nodeRes, RealArray& globRes,
                              unsigned char, int basis) const
{
  this->injectNodeVecMx(globRes,nodeRes,basis);
  return true;
}


bool ASMs2Dmx::getSolution (Matrix& sField, const Vector& locSol,
                            const IntVec& nodes) const
{
  return this->getSolutionMx(sField,locSol,nodes);
}


bool ASMs2Dmx::generateFEMTopology ()
{
  if (!surf) return false;

  if (m_basis.empty()) {
    if (ASMmxBase::compatibleSpace() &&
        (surf->order_u() < 3 || surf->order_v() < 3)) {
      std::cerr << "*** Compatible spaces cannot use a linear geometry." << std::endl;
      return false;
    }

    m_basis = ASMmxBase::establishBases(surf.get(), ASMmxBase::Type);

    // we need to project on something that is not one of our bases
    if (!projB) {
      if (ASMmxBase::Type == ASMmxBase::REDUCED_CONT_RAISE_BASIS1 ||
          ASMmxBase::Type == ASMmxBase::REDUCED_CONT_RAISE_BASIS2)
        projB.reset(ASMmxBase::adjustBasis(*surf,{SplineUtils::AdjustOp::Raise,
                                                  SplineUtils::AdjustOp::Raise}));
      else if (ASMmxBase::Type == ASMmxBase::SUBGRID)
        projB = m_basis.front();
      else if (ASMmxBase::compatibleSpace())
        projB = std::make_shared<Go::SplineSurface>(*surf);
      else // FULL_CONT_RAISE_BASISx
        projB = m_basis[2-itgBasis];
    }

    if (ASMmxBase::Type == ASMmxBase::SUBGRID) {
      projB2.reset(ASMmxBase::adjustBasis(*surf,{SplineUtils::AdjustOp::Raise,
                                                 SplineUtils::AdjustOp::Raise}));
      geomB = m_basis[1];
    } else if (ASMmxBase::compatibleSpace())
      geomB = projB;
    else
      geomB = m_basis[itgBasis-1];

    if (ASMmxBase::includeExtra)
      switch (ASMmxBase::Type) {
      case ASMmxBase::DIV_COMPATIBLE:
      case ASMmxBase::CURL_COMPATIBLE:
      case ASMmxBase::REDUCED_CONT_RAISE_BASIS1:
      case ASMmxBase::REDUCED_CONT_RAISE_BASIS2:
        m_basis.push_back(std::static_pointer_cast<Go::SplineSurface>(projB));
        break;
      case ASMmxBase::SUBGRID:
        m_basis.push_back(std::static_pointer_cast<Go::SplineSurface>(projB2));
        break;
      case FULL_CONT_RAISE_BASIS1:
        m_basis.push_back(m_basis[0]);
        break;
      case FULL_CONT_RAISE_BASIS2:
        m_basis.push_back(m_basis[1]);
        break;
      default:
        break;
      }

    surf.reset();
  }
  surf = m_basis[itgBasis-1];

  nb.clear();
  nb.reserve(m_basis.size());
  elem_size.clear();
  elem_size.reserve(m_basis.size());
  for (auto& it : m_basis) {
    nb.push_back(it->numCoefs_u()*it->numCoefs_v());
    elem_size.push_back(it->order_u()*it->order_v());
  }

  nnod = std::accumulate(nb.begin(), nb.end(), 0u);
  if (!nodeInd.empty() && !shareFE)
  {
    if (nodeInd.size() == nnod)
      return true;

    std::cerr <<" *** ASMs2Dmx::generateFEMTopology: Inconsistency between the"
              <<" number of FE nodes "<< nodeInd.size()
              <<"\n     and the number of spline coefficients "<< nnod
              <<" in the patch."<< std::endl;
    return false;
  }
  else if (shareFE == 'F')
    return true;

#ifdef SP_DEBUG
  size_t nbasis = 0;
  for (auto& it : m_basis) {
    std::cout <<"Basis "<< ++nbasis;
    std::cout <<":\nnumCoefs: "<< it->numCoefs_u() <<" "<< it->numCoefs_v();
    std::cout <<"\norder: "<< it->order_u() <<" "<< it->order_v();
    std::cout <<"\ndu:";
    for (int i1 = 0; i1 < it->numCoefs_u(); i1++)
      std::cout <<' '<< it->knotSpan(0,i1);
    std::cout <<"\ndv:";
    for (int i2 = 0; i2 < it->numCoefs_v(); i2++)
      std::cout <<' '<< it->knotSpan(1,i2);
    std::cout << std::endl;
  }
#endif

  firstEl = gEl;

  const Go::SplineSurface* itg = this->getBasis(ASM::INTEGRATION_BASIS);

  nel = (itg->numCoefs_u() - itg->order_u() + 1) *
        (itg->numCoefs_v() - itg->order_v() + 1);

  myMLGE.resize(nel,0);
  myMLGN.resize(nnod);
  myMNPC.resize(nel);
  myNodeInd.resize(nnod);

  size_t iel = 0, inod = 0;
  for (auto& it : m_basis)
    for (int i2 = 0; i2 < it->numCoefs_v(); i2++)
      for (int i1 = 0; i1 < it->numCoefs_u(); i1++)
      {
        myNodeInd[inod].I = i1;
        myNodeInd[inod].J = i2;
        myMLGN[inod++]    = ++gNod;
      }

  const size_t firstItgElmNode = this->getFirstItgElmNode();
  const size_t nElmNode = std::accumulate(elem_size.begin(),elem_size.end(),0u);

  // Create nodal connectivities for bases
  auto&& enumerate_elem = [this,&iel](const Go::SplineSurface& spline,
                                      size_t elm_node, int last_node)
  {
    for (int j = spline.order_v() - 1; j >= 0; j--)
      for (int i = spline.order_u() - 1; i >= 0; i--)
        myMNPC[iel][elm_node++] = last_node - spline.numCoefs_u()*j - i;
  };

  inod = std::accumulate(nb.begin(),nb.begin()+itgBasis-1,0u);
  auto knotv = itg->basis_v().begin();
  for (int i2 = 1; i2 <= itg->numCoefs_v(); i2++, ++knotv) {
    auto knotu = itg->basis_u().begin();
    for (int i1 = 1; i1 <= itg->numCoefs_u(); i1++, inod++, ++knotu)
      if (i1 >= itg->order_u() && i2 >= itg->order_v()) {
        if (itg->knotSpan(0,i1-1) > 0.0 && itg->knotSpan(1,i2-1) > 0.0) {
          myMLGE[iel] = ++gEl; // global element number over all patches

          myMNPC[iel].resize(nElmNode, 0);
          enumerate_elem(*itg, firstItgElmNode, inod);

          // find knot span for other bases
          size_t elem_ofs = 0;
          size_t basis_ofs = 0;
          int basis = 0;
          for (const std::shared_ptr<Go::SplineSurface>& spline : m_basis) {
            if (basis != itgBasis-1) {
              double ku = *knotu;
              double kv = *knotv;
              int iu = spline->basis_u().knotIntervalFuzzy(ku);
              int iv = spline->basis_v().knotIntervalFuzzy(kv);
              int iinod = basis_ofs + iv*spline->numCoefs_u() + iu;
              enumerate_elem(*spline, elem_ofs, iinod);
            }
            elem_ofs += elem_size[basis];
            basis_ofs += nb[basis++];
          }
        }

        ++iel;
      }
  }

#ifdef SP_DEBUG
  std::cout <<"NEL = "<< nel <<" NNOD = "<< nnod << std::endl;
#endif
  return true;
}


bool ASMs2Dmx::connectPatch (int edge, ASM2D& neighbor, int nedge, bool revers,
                             int basis, bool coordCheck, int thick)
{
  ASMs2Dmx* neighMx = dynamic_cast<ASMs2Dmx*>(&neighbor);
  if (!neighMx) return false;

  if (swapV && edge > 2) // Account for swapped parameter direction
    edge = 7-edge;

  if (neighMx->swapV && nedge > 2) // Account for swapped parameter direction
    nedge = 7-nedge;

  size_t nb1 = 0;
  for (size_t i = 1; i <= nb.size(); i++) {
    if (basis == 0 ? this->isContinuousBasis(i) : i == static_cast<size_t>(basis))
    {
      // A basis following the parametrization meets the basis of the
      // parameter of the neighbour it pairs with
      const int ni = this->dofsFollowParametrization(i) ?
        std::abs(ASMbase::pairedDirection(edge,nedge,revers,i)) : i;
      if (ni < 1 || ni > static_cast<int>(neighMx->nb.size()))
      {
        std::cerr <<" *** ASMs2Dmx::connectPatch: Edge "<< nedge
                  <<" of the neighbour pairs with no basis of it."
                  << std::endl;
        return false;
      }

      const size_t nb2 = std::accumulate(neighMx->nb.begin(),
                                         neighMx->nb.begin()+ni-1, size_t(0));
      if (!this->connectBasis(edge,*neighMx,nedge,revers,i,nb1,nb2,
                              coordCheck,thick,ni))
        return false;
    }

    nb1 += nb[i-1];
  }

  this->addNeighbor(neighMx);
  return true;
}


void ASMs2Dmx::closeBoundaries (int dir, int, int)
{
  size_t nbi = 1;
  for (size_t i = 0; i < nb.size(); nbi += nb[i++])
    this->ASMs2D::closeBoundaries(dir,1+i,nbi);
}


Vec3 ASMs2Dmx::getCoord (size_t inod) const
{
  if (inod > nodeInd.size() && inod <= MLGN.size())
  {
    // This is a node added due to constraints in local directions.
    // Find the corresponding original node (see constrainEdgeLocal)
    std::map<size_t,size_t>::const_iterator it = xnMap.find(inod);
    if (it != xnMap.end()) inod = it->second;
  }

#ifdef INDEX_CHECK
  if (inod < 1 || inod > nodeInd.size())
  {
    std::cerr <<" *** ASMs2Dmx::getCoord: Node index "<< inod
              <<" out of range [1,"<< nodeInd.size() <<"]."<< std::endl;
    return Vec3();
  }
#endif

  RealArray::const_iterator cit;
  const int I = nodeInd[inod-1].I;
  const int J = nodeInd[inod-1].J;

  size_t b = 0;
  size_t nbb = nb.front();
  while (nbb < inod)
    nbb += nb[++b];

  cit = m_basis[b]->coefs_begin()
      + (J*m_basis[b]->numCoefs_u()+I) * m_basis[b]->dimension();

  return RealArray(cit,cit+nsd);
}


bool ASMs2Dmx::getSize (int& n1, int& n2, int basis) const
{
  if (basis == 0)
    return this->ASMs2D::getSize(n1,n2);

  if (basis < 1 || basis > (int)m_basis.size())
    return false;

  n1 = m_basis[basis-1]->numCoefs_u();
  n2 = m_basis[basis-1]->numCoefs_v();
  return true;
}


bool ASMs2Dmx::integrate (Integrand& integrand,
                          GlobalIntegral& glInt,
                          const TimeDomain& time)
{
  if (!surf) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  PROFILE2("ASMs2Dmx::integrate(I)");

  bool separateGeometry = this->getBasis(ASM::GEOMETRY_BASIS) != surf.get();
  bool use2ndDer = integrand.getIntegrandType() & Integrand::SECOND_DERIVATIVES;
  bool useElmVtx = integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS;
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  piola = piolaType != 0;

  if (myCache.empty()) {
    myCache.emplace_back(std::make_unique<BasisFunctionCache>(*this));
    for (size_t b = 2; b <= this->getNoBasis(); ++b)
      myCache.emplace_back(std::make_unique<BasisFunctionCache>(*myCache.front(), b));
    if (separateGeometry)
      myCache.emplace_back(std::make_unique<BasisFunctionCache>(*myCache.front(),
                                                                ASM::GEOMETRY_BASIS));
  }

  for (std::unique_ptr<BasisFunctionCache>& cache : myCache) {
    cache->setIntegrand(&integrand);
    cache->init(use2ndDer ||
                (piola && cache->basis == ASM::GEOMETRY_BASIS) ? 2 : 1);
  }

  BasisFunctionCache& cache = *myCache.front();

  // Get Gaussian quadrature points and weights
  const std::array<int,2>& ng = cache.nGauss();
  const std::array<const double*,2>& xg = cache.coord();
  const std::array<const double*,2>& wg = cache.weight();

  const int p1 = surf->order_u();
  const int p2 = surf->order_v();
  const int n1 = surf->numCoefs_u();
  const int nel1 = n1 - p1 + 1;

  ThreadGroups oneGroup;
  if (glInt.threadSafe())
    oneGroup.oneStripe(nel, myElms);
  const ThreadGroups& groups = glInt.threadSafe() ? oneGroup : threadGroups;

  // === Assembly loop over all elements in the patch ==========================

  bool ok = true;
  for (size_t g = 0; g < groups.size() && ok; g++)
#pragma omp parallel for schedule(static)
    for (size_t t = 0; t < groups[g].size(); t++)
    {
      MxFiniteElement fe(elem_size);
      Matrix3D Hess;
      double dXidu[2];
      Matrix Xnod, Jac;
      double param[3] = { 0.0, 0.0, 0.0 };
      Vec4   X(param,time.t);
      for (size_t l = 0; l < groups[g][t].size() && ok; l++)
      {
        int iel = groups[g][t][l];
        if ((fe.age = this->getAge(iel,time.t)) < 0.0)
          continue; // zero-area or inactive element

        fe.idx = firstEl + iel;
        fe.iel = MLGE[iel];
        int i1 = p1 + iel % nel1;
        int i2 = p2 + iel / nel1;

        // Get element area in the parameter space
        double dA = 0.25*this->getParametricArea(1+iel);
        if (dA < 0.0) // topology error (probably logic error)
        {
          ok = false;
          break;
        }

        // Set up control point (nodal) coordinates for current element
        if (!this->getElementCoordinates(Xnod,1+iel))
        {
          ok = false;
          break;
        }

        if (useElmVtx)
          fe.h = this->getElementCorners(i1-1,i2-1,fe.XC);

        if (integrand.getIntegrandType() & Integrand::G_MATRIX)
        {
          // Element size in parametric space
          dXidu[0] = surf->knotSpan(0,i1-1);
          dXidu[1] = surf->knotSpan(1,i2-1);
        }

        // Initialize element quantities
        LocalIntegral* A = integrand.getLocalIntegral(elem_size,fe.iel,false);
        if (!integrand.initElement(MNPC[iel],fe,elem_size,nb,*A))
        {
          A->destruct();
          ok = false;
          break;
        }


        // --- Integration loop over all Gauss points in each direction --------

        size_t ip = 0;
        int jp = ((i2-p2)*nel1 + i1-p1)*ng[0]*ng[1];
        fe.iGP = firstIp + jp; // Global integration point counter

        for (int j = 0; j < ng[1]; j++)
          for (int i = 0; i < ng[0]; i++, ip++, fe.iGP++)
          {
            // Local element coordinates of current integration point
            fe.xi  = xg[0][i];
            fe.eta = xg[1][j];

            // Parameter values of current integration point
            fe.u = param[0] = cache.getParam(0,i1-p1,i);
            fe.v = param[1] = cache.getParam(1,i2-p2,j);

            // Fetch basis function derivatives at current integration point
            BasisValuesPtrs bfs(myCache.size());
            for (size_t b = 0; b < myCache.size(); ++b) {
              bfs[b] = &myCache[b]->getVals(iel,ip);
              if (b < m_basis.size())
                fe.basis(b+1) = bfs[b]->N;
            }

            // Compute Jacobian inverse of the coordinate mapping and
            // basis function derivatives w.r.t. Cartesian coordinates
            if (!fe.Jacobian(Jac,Xnod,itgBasis,bfs))
              ok = false;
            else if (piola)
              fe.piolaMapping(Jac,Xnod,bfs,
                              piolaType & Integrand::CONTRAVARIANT,
                              piolaType & Integrand::COVARIANT);

            // Compute Hessian of coordinate mapping and 2nd order derivatives
            if (use2ndDer && !fe.Hessian(Hess,Jac,Xnod,itgBasis,bfs))
              ok = false;

            // Compute G-matrix
            if (integrand.getIntegrandType() & Integrand::G_MATRIX)
              utl::getGmat(Jac,dXidu,fe.G);

            // Cartesian coordinates of current integration point
            X.assign(Xnod * (separateGeometry ? bfs.back()->N : fe.basis(itgBasis)));

            // Integration point weight
            fe.detJxW *= dA*wg[0][i]*wg[1][j];
            if (integrand.isAxiSymmetric())
              fe.detJxW *= 2.0*M_PI*X.x;

            // Evaluate the integrand and accumulate element contributions
            if (ok && !integrand.evalIntMx(*A,fe,time,X))
              ok = false;
          }

        // Finalize the element quantities
        if (ok && !integrand.finalizeElement(*A,fe,time,firstIp+jp))
          ok = false;

        // Assembly of global system integral
        if (ok && !glInt.assemble(A->ref(),fe.iel))
          ok = false;

        A->destruct();
      }
    }

  if (ASM::cachePolicy == ASM::PRE_CACHE)
    for (std::unique_ptr<BasisFunctionCache>& cache : myCache)
      cache->clear();

  return ok;
}


bool ASMs2Dmx::integrate (Integrand& integrand, int lIndex,
                          GlobalIntegral& glInt,
                          const TimeDomain& time)
{
  if (!surf) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  PROFILE2("ASMs2Dmx::integrate(B)");

  bool separateGeometry = this->getBasis(ASM::GEOMETRY_BASIS) != surf.get();
  bool useElmVtx = integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS;
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  bool usePiola  = piolaType != 0;

  // Get Gaussian quadrature points and weights
  const double* xg = GaussQuadrature::getCoord(nGauss);
  const double* wg = GaussQuadrature::getWeight(nGauss);
  if (!xg || !wg) return false;

  // Find the parametric direction of the edge normal {-2,-1, 1, 2}
  const int edgeDir = (lIndex%10+1) / ((lIndex%2) ? -2 : 2);

  const int t1 = abs(edgeDir);   // Tangent direction normal to the patch edge
  const int t2 = 3-abs(edgeDir); // Tangent direction along the patch edge

  // Compute parameter values of the Gauss points along the whole patch edge
  std::array<RealArray,2> gpar;
  for (int d = 0; d < 2; d++)
    if (-1-d == edgeDir)
      gpar[d] = { surf->startparam(d) };
    else if (1+d == edgeDir)
      gpar[d] = { surf->endparam(d) };
    else
      SplineUtils::getGaussParameters(gpar[d],nGauss,xg,surf->basis(d));

  // Extract the Neumann order flag (1 or higher) for the integrand
  integrand.setNeumannOrder(1 + lIndex/10);

  // Evaluate basis function derivatives at all integration points
  std::vector<std::vector<Go::BasisDerivsSf>> splinex(m_basis.size());
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < m_basis.size(); ++i)
    m_basis[i]->computeBasisGrid(gpar[0],gpar[1],splinex[i]);

  std::vector<Go::BasisDerivsSf> splineg1(m_basis.size());
  std::vector<Go::BasisDerivsSf2> splineg2(m_basis.size());
  if (separateGeometry) {
    if (usePiola)
      this->getBasis(ASM::GEOMETRY_BASIS)->computeBasisGrid(gpar[0],gpar[1],splineg2);
    else
      this->getBasis(ASM::GEOMETRY_BASIS)->computeBasisGrid(gpar[0],gpar[1],splineg1);
  }

  const int p1 = surf->order_u();
  const int p2 = surf->order_v();
  const int n1 = surf->numCoefs_u();
  const int n2 = surf->numCoefs_v();

  std::map<char,size_t>::const_iterator iit = firstBp.find(lIndex%10);
  size_t firstp = iit == firstBp.end() ? 0 : iit->second;

  MxFiniteElement fe(elem_size);
  fe.xi = fe.eta = edgeDir < 0 ? -1.0 : 1.0;
  fe.u = gpar[0].front();
  fe.v = gpar[1].front();
  double param[3] = { fe.u, fe.v, 0.0 };

  BasisValues bfs(splinex.size() + separateGeometry);
  Matrix Xnod, Jac;
  Vec4   X(param,time.t);
  Vec3   normal;


  // === Assembly loop over all elements on the patch edge =====================

  int iel = 0;
  for (int i2 = p2; i2 <= n2; i2++)
    for (int i1 = p1; i1 <= n1; i1++, iel++)
    {
      if (!this->isElementInPartition(iel))
        continue; // this element is in the partition of another process

      // Skip elements that are not on current boundary edge
      bool skipMe = false;
      switch (edgeDir)
      {
        case -1: if (i1 > p1) skipMe = true; break;
        case  1: if (i1 < n1) skipMe = true; break;
        case -2: if (i2 > p2) skipMe = true; break;
        case  2: if (i2 < n2) skipMe = true; break;
      }
      if (skipMe) continue;

      if ((fe.age = this->getAge(iel,time.t)) < 0.0)
        continue; // zero-area or inactive element

      fe.idx = firstEl + iel;
      fe.iel = MLGE[iel];

      // Get element edge length in the parameter space
      double dS = 0.5*this->getParametricLength(1+iel,t2);
      if (dS < 0.0) return false; // topology error (probably logic error)

      // Set up control point coordinates for current element
      if (!this->getElementCoordinates(Xnod,1+iel)) return false;

      if (useElmVtx)
        fe.h = this->getElementCorners(i1-1,i2-1,fe.XC);

      // Initialize element quantities
      LocalIntegral* A = integrand.getLocalIntegral(elem_size,fe.iel,true);
      if (!integrand.initElementBou(MNPC[iel],elem_size,nb,*A))
      {
        A->destruct();
        return false;
      }


      // --- Integration loop over all Gauss points along the edge -------------

      int ip = (t1 == 1 ? i2-p2 : i1-p1)*nGauss;
      fe.iGP = firstp + ip; // Global integration point counter

      bool ok = true;
      for (int i = 0; i < nGauss; i++, ip++, fe.iGP++)
      {
        // Local element coordinates and parameter values
        // of current integration point
        if (gpar[0].size() > 1)
        {
          fe.xi = xg[i];
          fe.u = param[0] = gpar[0][i+nGauss*(i1-p1)];
        }
        if (gpar[1].size() > 1)
        {
          fe.eta = xg[i];
          fe.v = param[1] = gpar[1][i+nGauss*(i2-p2)];
        }

        if (separateGeometry) {
          if (usePiola)
            SplineUtils::extractBasis(splineg2[ip],bfs.back().N,
                                      bfs.back().dNdu,bfs.back().d2Ndu2);
          else
            SplineUtils::extractBasis(splineg1[ip],bfs.back().N,bfs.back().dNdu);
        }

        // Fetch basis function derivatives at current integration point
        for (size_t b = 0; b < m_basis.size(); ++b)
          SplineUtils::extractBasis(splinex[b][ip],fe.basis(b+1),bfs[b].dNdu);

        // Compute Jacobian inverse of the coordinate mapping and
        // basis function derivatives w.r.t. Cartesian coordinates
        const double detJ = fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2);
        if (detJ < 0.0)
          ok = false;
        else if (usePiola) {
          const double dS_ip = fe.detJxW;
          fe.detJxW = detJ;
          fe.piolaMapping(Jac,Xnod,bfs,
                          piolaType & Integrand::CONTRAVARIANT,
                          piolaType & Integrand::COVARIANT);
          fe.detJxW = dS_ip;
        }

        if (edgeDir < 0) normal *= -1.0;

        // Cartesian coordinates of current integration point
        X.assign(Xnod * (separateGeometry ? bfs.back().N : fe.basis(itgBasis)));

        // Integration point weight
        fe.detJxW *= dS*wg[i];
        if (integrand.isAxiSymmetric())
          fe.detJxW *= 2.0*M_PI*X.x;

        // Evaluate the integrand and accumulate element contributions
        if (ok && !integrand.evalBouMx(*A,fe,time,X,normal))
          ok = false;
      }

      // Finalize the element quantities
      if (ok && !integrand.finalizeElementBou(*A,fe,time))
        ok = false;

      // Assembly of global system integral
      if (ok && !glInt.assemble(A->ref(),fe.iel))
        ok = false;

      A->destruct();

      if (!ok) return false;
    }

  return true;
}


double ASMs2Dmx::evalBoundaryPoint (int iel, short int lIndex,
                                    double s, double,
                                    MxFiniteElement& fe, Matrix& Xnod,
                                    Matrix& Jac, Vec3& normal, Vec3& X,
                                    int piola) const
{
  const Go::SplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != surf.get();

  // Find the parametric direction of the edge normal {-2,-1, 1, 2}
  const int edgeDir = (lIndex+1) / ((lIndex%2) ? -2 : 2);
  const size_t t1 = abs(edgeDir);   // Tangent direction normal to the edge
  const size_t t2 = 3-abs(edgeDir); // Tangent direction along the edge

  if (!this->getElementCoordinates(Xnod,iel))
    return -1.0;

  double ub[4];
  this->getElementBorders(iel,ub);
  const double p0 = ub[2*t2-2], p1 = ub[2*t2-1];
  const double par = p0 + s*(p1-p0);

  fe.u = t1 == 1 ? ub[edgeDir < 0 ? 0 : 1] : par;
  fe.v = t1 == 1 ? par : ub[edgeDir < 0 ? 2 : 3];

  const size_t nB = m_basis.size();
  BasisValues bfs(nB + separateGeometry);
  for (size_t b = 1; b <= nB; b++)
  {
    Go::BasisDerivsSf spline;
    this->getBasis(b)->computeBasis(fe.u,fe.v,spline,edgeDir < 0);
    SplineUtils::extractBasis(spline,fe.basis(b),bfs[b-1].dNdu);
  }

  if (separateGeometry)
  {
    if (piola)
    {
      Go::BasisDerivsSf2 spline;
      geo->computeBasis(fe.u,fe.v,spline,edgeDir < 0);
      SplineUtils::extractBasis(spline,bfs.back().N,
                                bfs.back().dNdu,bfs.back().d2Ndu2);
    }
    else
    {
      Go::BasisDerivsSf spline;
      geo->computeBasis(fe.u,fe.v,spline,edgeDir < 0);
      SplineUtils::extractBasis(spline,bfs.back().N,bfs.back().dNdu);
    }
  }

  const double detJ = fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2);
  if (detJ < 0.0)
    return detJ;

  if (piola)
  {
    const double dS = fe.detJxW;
    fe.detJxW = detJ;
    fe.piolaMapping(Jac,Xnod,bfs,
                    piola & Integrand::CONTRAVARIANT,
                    piola & Integrand::COVARIANT);
    fe.detJxW = dS;
  }

  if (edgeDir < 0)
    normal *= -1.0;

  X = Xnod * (separateGeometry ? bfs.back().N : fe.basis(itgBasis));

  fe.detJxW *= p1-p0;

  return fe.detJxW;
}


bool ASMs2Dmx::integrate (Integrand& integrand,
                          GlobalIntegral& glInt,
                          const TimeDomain& time,
                          const ASM::InterfaceChecker& iChk)
{
  if (!surf) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  if (this->getBasis(ASM::GEOMETRY_BASIS) != surf.get())
  {
    std::cerr <<" *** Jump integration not implemented for a separate geometry basis."
              << std::endl;
    return false;
  }
  if (!(integrand.getIntegrandType() & Integrand::INTERFACE_TERMS))
    return true; // silently ignore if no interface terms
  else if (integrand.getIntegrandType() & Integrand::NORMAL_DERIVS)
  {
    std::cerr <<" *** Normal derivatives not implemented for mixed integrands."
              << std::endl;
    return false;
  }
  else if (MLGE.size() > nel && MLGE.size() != 2*nel)
  {
    std::cerr <<" *** Interface elements not implemented for mixed integrands."
              << std::endl;
    return false;
  }

  PROFILE2("ASMs2Dmx::integrate(J)");

  // Get Gaussian quadrature points and weights
  const double* xg = GaussQuadrature::getCoord(nGauss);
  const double* wg = GaussQuadrature::getWeight(nGauss);
  if (!xg || !wg) return false;

  const int p1 = surf->order_u();
  const int p2 = surf->order_v();
  const int n1 = surf->numCoefs_u();
  const int n2 = surf->numCoefs_v();
  const size_t nB = m_basis.size();

  std::vector<size_t> elem_sizes2(elem_size);
  std::copy(elem_size.begin(),elem_size.end(),std::back_inserter(elem_sizes2));

  MxFiniteElement fe(elem_sizes2);
  Matrix        Xnod, Xnod2, Jac;
  Vec4          X(nullptr,time.t);
  Vec3          normal;
  double        u[2], v[2];


  // === Assembly loop over all elements in the patch ==========================

  int iel = 0;
  for (int i2 = p2; i2 <= n2; i2++)
    for (int i1 = p1; i1 <= n1; i1++, iel++)
    {
      if ((fe.age = this->getAge(iel,time.t)) < 0.0)
        continue; // zero-area or inactive element

      if (!this->isElementInPartition(iel))
        continue; // this element is in the partition of another process

      fe.idx = firstEl + iel;
      fe.iel = abs(MLGE[iel]);

      short int status = iChk.hasContribution(iel,i1,i2);
      if (!status) continue; // no interface contributions for this element

#if SP_DEBUG > 3
      std::cout <<"\n\nIntegrating interface terms for element "<< fe.iel
                << std::endl;
#endif

      // Set up control point (nodal) coordinates for current element
      if (!this->getElementCoordinates(Xnod,1+iel)) return false;

      // Compute parameter values of the element edges
      this->getElementBorders(i1-1,i2-1,u,v);

      if (integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS)
        fe.h = this->getElementCorners(i1-1,i2-1,fe.XC);

      // Initialize element quantities
      LocalIntegral* A = integrand.getLocalIntegral(elem_size,fe.iel);
      bool ok = integrand.initElement(MNPC[iel],fe,elem_size,nb,*A);
      size_t origSize = A->vec.size();

      // Loop over the element edges with contributions
      int bit = 8;
      for (int iedge = 4; iedge > 0 && status > 0 && ok; iedge--, bit /= 2)
        if (status & bit)
        {
          // Find the parametric direction of the edge normal {-2,-1, 1, 2}
          const int edgeDir = (iedge+1)/((iedge%2) ? -2 : 2);
          const int t1 = abs(edgeDir);   // Tangent direction normal to the edge
          const int t2 = 3-abs(edgeDir); // Tangent direction along the edge

          int kel = iel;
          if (t1 == 1)
            kel += iedge > 1  ? 1 : -1;
          else
            kel += iedge > 3 ? n1-p1+1 : -(n1-p1+1);

          // initialize neighbor element
          LocalIntegral* A_neigh = integrand.getLocalIntegral(elem_size,kel+1);
          ok = integrand.initElement(MNPC[kel],fe,elem_size,nb,*A_neigh);
          if (!A_neigh->vec.empty()) {
            A->vec.resize(origSize+A_neigh->vec.size());
            std::copy(A_neigh->vec.begin(), A_neigh->vec.end(), A->vec.begin()+origSize);
          }
          A_neigh->destruct();

          // The neighbor's own coordinates map its basis function derivatives
          if (!this->getElementCoordinates(Xnod2,1+kel))
            ok = false;

          // Get element edge length in the parameter space
          double dS = 0.5*this->getParametricLength(1+iel,t2);
          if (dS < 0.0) // topology error (probably logic error)
            ok = false;
          if (!ok) break;

          // --- Integration loop over all Gauss points along the edge ---------

          for (int i = 0; i < nGauss; i++)
          {
            // Local element coordinates and parameter values
            // of current integration point
            if (t1 == 1)
            {
              fe.xi = edgeDir;
              fe.eta = xg[i];
              fe.u = edgeDir > 0 ? u[1] : u[0];
              fe.v = 0.5*((v[1]-v[0])*xg[i] + v[1]+v[0]);
              fe.p = p1 - 1;
            }
            else
            {
              fe.xi = xg[i];
              fe.eta = edgeDir/2;
              fe.u = 0.5*((u[1]-u[0])*xg[i] + u[1]+u[0]);
              fe.v = edgeDir > 0 ? v[1] : v[0];
              fe.p = p2 - 1;
            }

            // Fetch basis function derivatives at current integration point
            BasisValues bfs(2*nB);
            for (size_t b = 1; b <= nB; b++) {
              Go::BasisDerivsSf spline;
              this->getBasis(b)->computeBasis(fe.u,fe.v,spline,edgeDir < 0);
              SplineUtils::extractBasis(spline,fe.basis(b),bfs[b-1].dNdu);
              this->getBasis(b)->computeBasis(fe.u,fe.v,spline,edgeDir > 0);
              SplineUtils::extractBasis(spline,fe.basis(nB+b),bfs[nB+b-1].dNdu);
            }

            // Compute basis function derivatives and the edge normal
            if (fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2,nB,&Xnod2) < 0.0)
              ok = false;

            if (edgeDir < 0) normal *= -1.0;

            // Cartesian coordinates of current integration point
            X.assign(Xnod * fe.basis(itgBasis));

            // Integration point weight
            fe.detJxW *= dS*wg[i];
            if (integrand.isAxiSymmetric())
              fe.detJxW *= 2.0*M_PI*X.x;

            // Evaluate the integrand and accumulate element contributions
            if (ok && !integrand.evalIntMx(*A,fe,time,X,normal))
              ok = false;
          }
        }

      // Finalize the element quantities
      if (ok && !integrand.finalizeElement(*A,fe,time))
        ok = false;

      // Assembly of global system integral
      if (ok && !glInt.assemble(A->ref(),fe.iel))
        ok = false;

      A->destruct();

      if (!ok) return false;
    }

  return true;
}


int ASMs2Dmx::evalPoint (const double* xi, double* param, Vec3& X) const
{
  if (!surf) return -2;

  param[0] = (1.0-xi[0])*surf->startparam_u() + xi[0]*surf->endparam_u();
  param[1] = (1.0-xi[1])*surf->startparam_v() + xi[1]*surf->endparam_v();

  SplineUtils::point(X,param[0],param[1],surf.get());

  // Check if this point matches any of the control points (nodes)
  return this->searchCtrlPt(m_basis.front()->coefs_begin(),
                            m_basis.front()->coefs_end(), X,
                            m_basis.front()->dimension());
}


bool ASMs2Dmx::evalSolution (Matrix& sField, const Vector& locSol,
                             const RealArray* gpar, bool regular, int, int nf) const
{
  // Evaluate the basis functions at all points
  std::vector<std::vector<Go::BasisPtsSf>> splinex(m_basis.size());
  if (regular)
  {
    for (size_t b = 0; b < m_basis.size(); ++b)
      m_basis[b]->computeBasisGrid(gpar[0],gpar[1],splinex[b]);
  }
  else if (gpar[0].size() == gpar[1].size())
  {
    for (size_t b = 0; b < m_basis.size(); ++b) {
      splinex[b].resize(gpar[0].size());
      for (size_t i = 0; i < splinex[b].size(); i++)
        m_basis[b]->computeBasis(gpar[0][i],gpar[1][i],splinex[b][i]);
    }
  }
  else
    return false;

  std::vector<size_t> nc(std::max(nb.size(), nfx.size()), 0);
  if (nf)
    nc.front() = nf;
  else
    std::copy(nfx.begin(), nfx.end(), nc.begin());

  if (std::inner_product(nb.begin(), nb.end(), nc.begin(), 0u) != locSol.size())
    return false;

  Matrix Xtmp;
  Vector Ytmp, Ztmp;

  // Evaluate the primary solution field at each point
  size_t nPoints = splinex.front().size();
  sField.resize(std::accumulate(nc.begin(),nc.end(),0u),nPoints);
  for (size_t i = 0; i < nPoints; i++)
  {
    size_t comp = 0;
    for (size_t b = 0; b < m_basis.size(); ++b) {
      if (nc[b] == 0)
        continue;
      IntVec ip;
      scatterInd(m_basis[b]->numCoefs_u(),m_basis[b]->numCoefs_v(),
                 m_basis[b]->order_u(),m_basis[b]->order_v(),
                 splinex[b][i].left_idx,ip);

      utl::gather(ip,nc[b],locSol,Xtmp,comp);
      if (b == 0)
        Xtmp.multiply(splinex[b][i].basisValues,Ytmp);
      else {
        Xtmp.multiply(splinex[b][i].basisValues,Ztmp);
        Ytmp.push_back(Ztmp.begin(),Ztmp.end());
      }
      comp += nc[b]*nb[b];
    }
    sField.fillColumn(1+i,Ytmp);
  }

  return true;
}


bool ASMs2Dmx::evalSolutionPiola (Matrix& sField, const Vector& locSol,
                                  const RealArray* gpar, bool regular,
                                  bool includeUnmapped) const
{
  // Evaluate the basis functions at all points
  std::vector<std::vector<Go::BasisPtsSf>> splinex(m_basis.size());
  std::vector<Go::BasisDerivsSf> splineg;

  if (std::any_of(nfx.begin(), nfx.begin() + 2,
                  [](const unsigned char in) { return in > 1; })) {
    std::cerr << "*** ASMs2Dmx::evalSolution: Piola mapping requires "
              << "a single field on each Piola mapped basis" << std::endl;
    return false;
  }

  const size_t nbf = std::min(nb.size(), nfx.size());
  const size_t lenAll = std::inner_product(nb.begin(), nb.begin() + nbf,
                                           nfx.begin(), 0u);
  const size_t lenVel = nb[0] + nb[1];
  const size_t len = includeUnmapped ? lenAll : lenVel;
  const size_t nFields = includeUnmapped
                       ? std::accumulate(nfx.begin(), nfx.end(), 0) : 2;

  if (locSol.size() != len && !(!includeUnmapped && locSol.size() == lenAll)) {
    std::cerr << "*** ASMs2Dmx::evalSolutionPiola: Unexpected solution size ("
              << locSol.size() << "), expected " << len;
    if (!includeUnmapped && lenAll != len)
      std::cerr << " or " << lenAll;
    std::cerr << std::endl;
    return false;
  }
  const size_t nBasis = includeUnmapped ? nfx.size() : 2;

  const Go::SplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);

  if (regular)
  {
    for (size_t b = 0; b < nBasis; ++b)
      m_basis[b]->computeBasisGrid(gpar[0],gpar[1],splinex[b]);
    geo->computeBasisGrid(gpar[0],gpar[1],splineg);
  }
  else if (gpar[0].size() == gpar[1].size())
  {
    for (size_t b = 0; b < nBasis; ++b) {
      splinex[b].resize(gpar[0].size());
#pragma omp critical
      for (size_t i = 0; i < splinex[b].size(); i++)
        m_basis[b]->computeBasis(gpar[0][i],gpar[1][i],splinex[b][i]);
    }
    splineg.resize(gpar[0].size());
#pragma omp critical
    for (size_t i = 0; i < splineg.size(); i++)
      geo->computeBasis(gpar[0][i],gpar[1][i],splineg[i]);
  }
  else
    return false;

  Vector Ytmp;
  std::vector<Vector> coefs(nfx.size());

  // Evaluate the primary solution field at each point
  size_t nPoints = splinex.front().size();
  sField.resize(nFields, nPoints);
  for (size_t i = 0; i < nPoints; i++)
  {
    size_t comp = 0;
    MxFiniteElement fe(elem_size);
    for (size_t b = 0; b < nBasis; ++b) {
      IntVec ip;
      scatterInd(m_basis[b]->numCoefs_u(),m_basis[b]->numCoefs_v(),
                 m_basis[b]->order_u(),m_basis[b]->order_v(),
                 splinex[b][i].left_idx,ip);

      utl::gather(ip,nfx[b],locSol,coefs[b],comp);
      comp += nb[b]*nfx[b];
    }

    BasisFunctionVals bf;
    SplineUtils::extractBasis(splineg[i], bf.N, bf.dNdu);
    Matrix Xnod;
    this->getElementCoordinatesPrm(Xnod,
                                   splineg[i].param[0], splineg[i].param[1]);
    Matrix J;
    J.multiply(Xnod, bf.dNdu);
    fe.basis(1) = splinex[0][i].basisValues;
    fe.basis(2) = splinex[1][i].basisValues;
    // A curl-compatible space is mapped covariantly, others contravariantly
    const Matrix* P = &fe.P_contra.N;
    if (ASMmxBase::Type == ASMmxBase::CURL_COMPATIBLE) {
      Matrix Ji(J);
      Ji.inverse();
      fe.covariantPiolaBasis(Ji);
      P = &fe.P_co.N;
    }
    else
      fe.piolaBasis(J.det(),J);
    coefs.front().push_back(coefs[1].begin(), coefs[1].end());
    P->multiply(coefs.front(), Ytmp);
    if (includeUnmapped)
      for (size_t b = 2; b < nfx.size(); ++b)
        for (size_t k = 0; k < nfx[b]; ++k)
          Ytmp.push_back(coefs[b].dot(splinex[b][i].basisValues, k, nfx[b]));
    sField.fillColumn(1+i,Ytmp);
  }

  return true;
}


bool ASMs2Dmx::evalSolution (Matrix& sField, const IntegrandBase& integrand,
                             const RealArray* gpar, bool regular) const
{
  sField.resize(0,0);

  const Go::SplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != surf.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  const bool usePiola = piolaType != 0;

  // Evaluate the basis functions and their derivatives at all points
  std::vector<std::vector<Go::BasisDerivsSf>> splinex(m_basis.size());
  std::vector<Go::BasisDerivsSf2> splineg2;
  std::vector<Go::BasisDerivsSf> splineg1;
  if (regular)
  {
    for (size_t b = 0; b < m_basis.size(); ++b)
      m_basis[b]->computeBasisGrid(gpar[0],gpar[1],splinex[b]);
    if (separateGeometry) {
      if (usePiola)
        geo->computeBasisGrid(gpar[0],gpar[1],splineg2);
      else
        geo->computeBasisGrid(gpar[0],gpar[1],splineg1);
    }
  }
  else if (gpar[0].size() == gpar[1].size())
  {
    for (size_t b = 0; b < m_basis.size(); ++b) {
      splinex[b].resize(gpar[0].size());
      for (size_t i = 0; i < splinex[b].size(); i++)
        m_basis[b]->computeBasis(gpar[0][i],gpar[1][i],splinex[b][i]);
    }
    if (separateGeometry) {
      if (usePiola)
        splineg2.resize(gpar[0].size());
      else
        splineg1.resize(gpar[0].size());
      for (size_t i = 0; i < gpar[0].size(); i++)
        if (usePiola)
          geo->computeBasis(gpar[0][i],gpar[1][i],splineg2[i]);
        else
          geo->computeBasis(gpar[0][i],gpar[1][i],splineg1[i]);
    }
  }

  // Fetch nodal (control point) coordinates
  Matrix Xnod, Xtmp;
  this->getNodalCoordinates(Xnod,true);

  MxFiniteElement fe(elem_size,firstIp);
  Vector          solPt;
  BasisValues     bfs(m_basis.size() + separateGeometry);
  Matrix          Jac;
  double          param[3] = { 0.0, 0.0, 0.0 };
  Vec4            X(param,integrand.getTimeLevel());

  // Evaluate the secondary solution field at each point
  size_t nPoints = splinex[0].size();
  for (size_t i = 0; i < nPoints; i++, fe.iGP++)
  {
    // Fetch indices of the non-zero basis functions at this point
    IntMat ip(m_basis.size());
    IntVec ipa;
    size_t ofs = 0;
    for (size_t b = 0; b < m_basis.size(); ++b) {
      scatterInd(m_basis[b]->numCoefs_u(),m_basis[b]->numCoefs_v(),
                 m_basis[b]->order_u(),m_basis[b]->order_v(),
                 splinex[b][i].left_idx,ip[b]);

      // Fetch associated control point coordinates
      if (!separateGeometry && b == static_cast<size_t>(itgBasis)-1)
        utl::gather(ip[itgBasis-1], nsd, Xnod, Xtmp);

      for (int& c : ip[b]) c += ofs;
      ipa.insert(ipa.end(), ip[b].begin(), ip[b].end());
      ofs += nb[b];
    }
    if (separateGeometry) {
      ip.front().clear();
      scatterInd(geo->numCoefs_u(),geo->numCoefs_v(),
                 geo->order_u(),geo->order_v(),
                 usePiola ? splineg2[i].left_idx : splineg1[i].left_idx,
                 ip.front());

      utl::gather(ip.front(), nsd, Xnod, Xtmp);
    }

    fe.u = param[0] = splinex[0][i].param[0];
    fe.v = param[1] = splinex[0][i].param[1];

    // Fetch basis function derivatives at current integration point
    for (size_t b = 0; b < splinex.size(); ++b)
      SplineUtils::extractBasis(splinex[b][i],
                                b < m_basis.size() ? fe.basis(b+1) : bfs[b].N,
                                bfs[b].dNdu);

    if (separateGeometry) {
      if (usePiola)
        SplineUtils::extractBasis(splineg2[i],bfs.back().N,
                                  bfs.back().dNdu,bfs.back().d2Ndu2);
      else
        SplineUtils::extractBasis(splineg1[i],bfs.back().N,bfs.back().dNdu);
    }

    // Compute Jacobian inverse of the coordinate mapping and
    // basis function derivatives w.r.t. Cartesian coordinates
    if (!fe.Jacobian(Jac,Xtmp,itgBasis,bfs))
      continue; // skip singular points

    if (usePiola)
      fe.piolaMapping(Jac,Xtmp,bfs,
                      piolaType & Integrand::CONTRAVARIANT,
                      piolaType & Integrand::COVARIANT);

    // Cartesian coordinates of current integration point
    X.assign(Xtmp * (separateGeometry ? bfs.back().N : fe.basis(itgBasis)));

    // Now evaluate the solution field
    if (!integrand.evalSol(solPt,fe,X,ipa,elem_size,nb))
      return false;
    else if (sField.empty())
      sField.resize(solPt.size(),nPoints,true);

    sField.fillColumn(1+i,solPt);
  }

  return true;
}


void ASMs2Dmx::generateThreadGroups (const Integrand& integrand, bool silence,
                                     bool ignoreGlobalLM)
{
  if (threadGroups.stripDir == ThreadGroups::NONE)
  {
    threadGroups.oneGroup(nel);
    return;
  }

  int p1 = 0, p2 = 0;
  for (const auto& it : m_basis) {
    if (it->order_u() > p1)
      p1 = it->order_u();
    if (it->order_v() > p2)
      p2 = it->order_v();
  }

  // with subgrid we need to increase the strip size to avoid
  // problems for basis 1 (which has half the element size)
  if (ASMmxBase::Type == ASMmxBase::SUBGRID) {
    p1 += 1 + (p1 % 2);
    p2 += 1 + (p2 % 2);
  }

  this->ASMs2D::generateThreadGroups(p1-1, p2-1, silence, ignoreGlobalLM);
}


void ASMs2Dmx::getBoundaryNodes (int lIndex, IntVec& nodes, int basis,
                                 int thick, int, bool local) const
{
  if (basis > 0)
    this->ASMs2D::getBoundaryNodes(lIndex, nodes, basis, thick, 0, local);
  else for (size_t b = 1; b <= m_basis.size(); b++)
    this->ASMs2D::getBoundaryNodes(lIndex, nodes, b, thick, 0, local);
}


int ASMs2Dmx::getFirstItgElmNode () const
{
  return std::accumulate(elem_size.begin(), elem_size.begin() + itgBasis-1, 0);
}


int ASMs2Dmx::getLastItgElmNode () const
{
  return std::accumulate(elem_size.begin(), elem_size.begin() + itgBasis, -1);
}


bool ASMs2Dmx::separateProjectionBasis () const
{
  return std::none_of(m_basis.begin(),
                      includeExtra ? m_basis.end()-1 : m_basis.end(),
                      [this](const std::shared_ptr<Go::SplineSurface>& entry)
                      { return entry == projB; });
}
