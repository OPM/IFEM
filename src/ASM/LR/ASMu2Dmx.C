// $Id$
//==============================================================================
//!
//! \file ASMu2Dmx.C
//!
//! \date May 7 2015
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Driver for assembly of unstructured 2D spline mixed FE models.
//!
//==============================================================================

#include "ASMu2Dmx.h"

#include "GoTools/geometry/SplineSurface.h"

#include "LRSpline/LRSplineSurface.h"
#include "LRSpline/Element.h"
#include "LRSpline/Basisfunction.h"

#include "TimeDomain.h"
#include "FiniteElement.h"
#include "Function.h"
#include "GlobalIntegral.h"
#include "IFEM.h"
#include "LocalIntegral.h"
#include "IntegrandBase.h"
#include "CoordinateMapping.h"
#include "GaussQuadrature.h"
#include "SplineUtils.h"
#include "Point.h"
#include "Profiler.h"
#include "Vec3.h"

#include <array>
#include <fstream>
#include <numeric>
#include <sstream>
#include <utility>


ASMu2Dmx::ASMu2Dmx (unsigned char n_s, const CharVec& n_f)
  : ASMu2D(n_s, *std::max_element(n_f.begin(),n_f.end())), ASMmxBase(n_f)
{
  threadBasis = nullptr;
}


ASMu2Dmx::ASMu2Dmx (const ASMu2Dmx& patch, const CharVec& n_f)
  : ASMu2D(patch), ASMmxBase(n_f[0]==0?patch.nfx:n_f),
    m_basis(patch.m_basis)
{
  threadBasis = patch.threadBasis;
  nfx = patch.nfx;
  nb =  patch.nb;
}


const LR::LRSplineSurface* ASMu2Dmx::getBasis (int basis) const
{
  if (basis < 1)
    return this->ASMu2D::getBasis(basis);

  if (basis > static_cast<int>(m_basis.size()))
    return nullptr;

  return m_basis[basis-1].get();
}


LR::LRSplineSurface* ASMu2Dmx::getBasis (int basis)
{
  return const_cast<LR::LRSplineSurface*>(std::as_const(*this).getBasis(basis));
}


bool ASMu2Dmx::readBasis (std::istream& is, size_t basis)
{
  if (basis < 1 || basis > nfx.size())
    return false;

  if (m_basis.empty())
  {
    m_basis.resize(nfx.size());
    nb.resize(nfx.size(), 0);
  }

  m_basis[--basis] = std::make_shared<LR::LRSplineSurface>();
  is >> *m_basis[basis];
  nb[basis] = m_basis[basis]->nBasisFunctions();
  m_basis[basis]->generateIDs();

  return true;
}


void ASMu2Dmx::clear (bool retainGeometry)
{
  if (!retainGeometry) {
    // Erase the spline data
    for (SplinePtr& patch : m_basis)
      patch.reset();

    m_basis.clear();
  }

  // Erase the FE data
  this->ASMu2D::clear(retainGeometry);
}


size_t ASMu2Dmx::getNoNodes (int basis) const
{
  if (basis > (int)nb.size() || basis < 1)
    return this->ASMbase::getNoNodes(basis);

  return nb[basis-1];
}


unsigned char ASMu2Dmx::getNoFields (int basis) const
{
  if (basis > (int)m_basis.size() || basis < 0)
    basis = 0;

  if (basis == 0)
    return std::accumulate(nfx.begin(), nfx.end(), 0);

  return nfx[basis-1];
}


unsigned char ASMu2Dmx::getNodalDOFs (size_t inod) const
{
  if (this->isLMn(inod)) return nLag;
  size_t nbc=0;
  for (size_t i=0;i<nb.size();++i)
    if (inod <= (nbc+=nb[i]))
      return nfx[i];

  return nfx[0];
}


char ASMu2Dmx::getNodeType (size_t inod) const
{
  if (this->isLMn(inod))
    return 'L';
  size_t nbc=nb.front();
  if (inod <= nbc)
    return 'D';
  else for (size_t i = 1; i < nb.size(); i++)
    if (inod <= (nbc += nb[i]))
      return 'O'+i;

  return 'X';
}


void ASMu2Dmx::initMADOF (const int* sysMadof)
{
  this->initMx(MLGN,sysMadof);
}


void ASMu2Dmx::extractNodeVec (const RealArray& globRes, RealArray& nodeVec,
                               unsigned char, int basis) const
{
  this->extractNodeVecMx(globRes,nodeVec,basis);
}


bool ASMu2Dmx::injectNodeVec (const RealArray& nodeRes, RealArray& globRes,
                              unsigned char, int basis) const
{
  this->injectNodeVecMx(globRes,nodeRes,basis);
  return true;
}


bool ASMu2Dmx::getSolution (Matrix& sField, const Vector& locSol,
                            const IntVec& nodes) const
{
  return this->getSolutionMx(sField,locSol,nodes);
}


bool ASMu2Dmx::generateFEMTopology ()
{
  if (!myMLGN.empty())
    return true;

  auto createLR = [this](Go::SplineSurface& srf)
                  {
                    if (srf.rational())
                      return this->createLRNurbs(srf);
                    else
                      return std::make_shared<LR::LRSplineSurface>(&srf);
                  };

  if (tensorPrjBas)
  {
    projB = createLR(*tensorPrjBas);
    delete tensorPrjBas;
    tensorPrjBas = nullptr;
  }

  if (m_basis.empty()) {
    if (ASMmxBase::compatibleSpace() &&
        (tensorspline->order_u() < 3 || tensorspline->order_v() < 3)) {
      std::cerr << "*** Compatible spaces cannot use a linear geometry." << std::endl;
      return false;
    }

    SurfaceVec svec = ASMmxBase::establishBases(tensorspline, ASMmxBase::Type);
    for (size_t b = 0; b < svec.size(); b++)
      m_basis.push_back(createLR(*svec[b]));

    std::unique_ptr<Go::SplineSurface> otherBasis;
    if (!ASMmxBase::compatibleSpace())
      otherBasis.reset(ASMmxBase::adjustBasis(*tensorspline,{SplineUtils::AdjustOp::Raise,
                                                             SplineUtils::AdjustOp::Raise}));

    // we need to project on something that is not one of our bases
    if (!projB) {
      if (ASMmxBase::Type == ASMmxBase::REDUCED_CONT_RAISE_BASIS1 ||
          ASMmxBase::Type == ASMmxBase::REDUCED_CONT_RAISE_BASIS2)
        projB = createLR(*otherBasis);
      else if (ASMmxBase::Type == ASMmxBase::SUBGRID)
        projB = m_basis.front();
      else if (ASMmxBase::compatibleSpace())
        projB = createLR(*tensorspline);
      else // FULL_CONT_RAISE_BASISx
        projB = m_basis[2-ASMmxBase::itgBasis];
    }

    if (ASMmxBase::Type == ASMmxBase::SUBGRID) {
      projB2 = refB = createLR(*otherBasis);
      geomB = m_basis[1];
    } else if (ASMmxBase::compatibleSpace())
      geomB = refB = projB;
    else {
      refB = projB;
      geomB = m_basis[itgBasis-1];
    }

    if (ASMmxBase::includeExtra)
      switch (ASMmxBase::Type) {
        case ASMmxBase::DIV_COMPATIBLE:
        case ASMmxBase::CURL_COMPATIBLE:
        case ASMmxBase::REDUCED_CONT_RAISE_BASIS1:
        case ASMmxBase::REDUCED_CONT_RAISE_BASIS2:
          m_basis.push_back(std::static_pointer_cast<LR::LRSplineSurface>(projB)); break;
        case ASMmxBase::SUBGRID:
          m_basis.push_back(std::static_pointer_cast<LR::LRSplineSurface>(projB2)); break;
        case FULL_CONT_RAISE_BASIS1: m_basis.push_back(m_basis[0]); break;
        case FULL_CONT_RAISE_BASIS2: m_basis.push_back(m_basis[1]); break;
        case NONE: break;
      }

    is_rational = tensorspline->rational();
    delete tensorspline;
    tensorspline = nullptr;
  }
  projB->generateIDs();
  refB->generateIDs();
  lrspline = m_basis[itgBasis-1];

  nb.clear();
  nb.reserve(m_basis.size());
  for (const SplinePtr& it : m_basis) {
    nb.push_back(it->nBasisFunctions());
#ifdef SP_DEBUG
    std::cout <<"Basis "<< nb.size()
              <<":\nnumCoefs: "<< nb.back()
              <<"\norder: "<< it->order(0) <<" "<< it->order(1) << std::endl;
#endif
  }

  if (shareFE == 'F') return true;

  firstEl = gEl;

  nel = m_basis[itgBasis-1]->nElements();
  nnod = std::accumulate(nb.begin(), nb.end(), 0);

  myMLGE.resize(nel,0);
  myMLGN.resize(nnod);
  myMNPC.resize(nel);
  for (SplinePtr& it : m_basis)
    it->generateIDs();

  size_t iel = 0;
  for (const LR::Element* el1 : m_basis[itgBasis-1]->getAllElements())
  {
    size_t nfunc = 0;
    for (const SplinePtr& it : m_basis)
      nfunc += it->getElement(it->getElementContaining(el1->midpoint()))->nBasisFunctions();
    myMNPC[iel].resize(nfunc);

    size_t lnod = 0, ofs = 0;
    for (const SplinePtr& it : m_basis) {
      const LR::Element* el2 = it->getElement(it->getElementContaining(el1->midpoint()));
      for (LR::Basisfunction* b : el2->support())
        myMNPC[iel][lnod++] = b->getId() + ofs;
      ofs += it->nBasisFunctions();
    }

    myMLGE[iel++] = ++gEl; // global element number over all patches
  }

  for (size_t inod = 0; inod < nnod; ++inod)
    myMLGN[inod] = ++gNod;

#ifdef SP_DEBUG
  std::cout <<"NEL = "<< nel <<" NNOD = "<< nnod << std::endl;
#endif

  this->generateBezierBasis();
  this->generateBezierExtraction();

  return true;
}


bool ASMu2Dmx::integrate (Integrand& integrand,
                          GlobalIntegral& glInt,
                          const TimeDomain& time)
{
  if (m_basis.empty()) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  PROFILE2("ASMu2Dmx::integrate(I)");

  if (integrand.getReducedIntegration(nGauss))
  {
    std::cerr <<" *** Reduced integration not available for mixed LR splines"
              << std::endl;
    return false;
  }

  bool use2ndDer = integrand.getIntegrandType() & Integrand::SECOND_DERIVATIVES;
  const bool separateGeometry = this->getBasis(ASM::GEOMETRY_BASIS) != lrspline.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  const bool piolaMapping = piola = piolaType != 0;

  if (myCache.empty()) {
    myCache.emplace_back(std::make_unique<BasisFunctionCache>(*this, 1));
    const BasisFunctionCache& c = static_cast<const BasisFunctionCache&>(*myCache.front());
    for (size_t b = 2; b <= this->getNoBasis(); ++b)
      myCache.emplace_back(std::make_unique<BasisFunctionCache>(c,b));
    if (separateGeometry)
      myCache.emplace_back(std::make_unique<BasisFunctionCache>(c, ASM::GEOMETRY_BASIS));
  }

  for (std::unique_ptr<ASMu2D::BasisFunctionCache>& cache : myCache) {
    cache->setIntegrand(&integrand);
    cache->init(use2ndDer ||
                (piolaMapping && cache->basis == ASM::GEOMETRY_BASIS) ? 2 : 1);
  }

  ASMu2D::BasisFunctionCache& cache = *myCache.front();

  const std::array<int,2>& ng = cache.nGauss();
  const std::array<const double*,2>& xg = cache.coord();
  const std::array<const double*,2>& wg = cache.weight();

  ThreadGroups oneGroup;
  if (glInt.threadSafe())
    oneGroup.oneGroup(nel, myElms);
  const IntMat& groups = glInt.threadSafe() ? oneGroup[0] : threadGroups[0];

  // === Assembly loop over all elements in the patch ==========================

  bool ok = true;
  for (size_t t = 0; t < groups.size() && ok; ++t)
#pragma omp parallel for schedule(static)
    for (size_t e = 0; e < groups[t].size(); ++e)
    {
      if (!ok)
        continue;

      std::vector<int>    els;
      std::vector<size_t> elem_sizes;
      this->getElementsAt(threadBasis->getElement(groups[t][e])->midpoint(),els,&elem_sizes);

      MxFiniteElement fe(elem_sizes);
      Matrix   Xnod, Jac;
      Matrix3D Hess;
      double   dXidu[2];
      double   param[3] = { 0.0, 0.0, 0.0 };
      Vec4     X(param,time.t);

      int geoEl = els[itgBasis-1]-1;
      fe.idx = firstEl + geoEl;
      fe.iel = MLGE[geoEl];

      // Get element area in the parameter space
      const LR::Element* el = lrspline->getElement(geoEl);
      double dA = 0.25*el->area();
      if (dA < 0.0)
      {
        ok = false; // topology error (probably logic error)
        continue;
      }

      // Set up control point (nodal) coordinates for current element
      if (!this->getElementCoordinates(Xnod,1+geoEl))
      {
        ok = false;
        continue;
      }

      if (integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS)
        fe.h = this->getElementCorners(1+geoEl,fe.XC);

      if (integrand.getIntegrandType() & Integrand::G_MATRIX)
      {
        // Element size in parametric space
        dXidu[0] = el->umax() - el->umin();
        dXidu[1] = el->vmax() - el->vmin();
      }

      // Initialize element quantities
      LocalIntegral* A = integrand.getLocalIntegral(elem_sizes,fe.iel);
      if (!integrand.initElement(MNPC[geoEl],fe,elem_sizes,nb,*A))
      {
        A->destruct();
        ok = false;
        continue;
      }

      // --- Integration loop over all Gauss points in each direction ----------

      int jp = geoEl*ng[0]*ng[1];
      fe.iGP = firstIp + jp; // Global integration point counter

      size_t ig = 0;
      for (int j = 0; j < ng[1]; j++)
        for (int i = 0; i < ng[0]; i++, fe.iGP++, ig++)
        {
          // Local element coordinates of current integration point
          fe.xi  = xg[0][i];
          fe.eta = xg[1][j];

          // Parameter values of current integration point
          fe.u = param[0] = cache.getParam(0,geoEl,i);
          fe.v = param[1] = cache.getParam(1,geoEl,j);

          BasisValuesPtrs bfs(myCache.size());
          for (size_t b = 0; b < bfs.size(); ++b) {
            bfs[b] = &myCache[b]->getVals(geoEl,ig);
            if (b < m_basis.size())
              fe.basis(b+1) = bfs[b]->N;
          }

          // Compute Jacobian inverse of the coordinate mapping and
          // basis function derivatives w.r.t. Cartesian coordinates
          if (!fe.Jacobian(Jac,Xnod,itgBasis,bfs))
            ok = false;
          else if (piolaMapping)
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

  if (ASM::cachePolicy == ASM::PRE_CACHE)
    for (std::unique_ptr<ASMu2D::BasisFunctionCache>& cache : myCache)
      cache->clear();

  return ok;
}


bool ASMu2Dmx::integrate (Integrand& integrand, int lIndex,
                          GlobalIntegral& glInt,
                          const TimeDomain& time)
{
  if (m_basis.empty()) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  PROFILE2("ASMu2Dmx::integrate(B)");

  const LR::LRSplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != lrspline.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  const bool piolaMapping = piolaType != 0;

  // Get Gaussian quadrature points and weights
  int nGP = integrand.getBouIntegrationPoints(nGauss);
  const double* xg = GaussQuadrature::getCoord(nGP);
  const double* wg = GaussQuadrature::getWeight(nGP);
  if (!xg || !wg) return false;

  // Find the parametric direction of the edge normal {-2,-1, 1, 2}
  const int edgeDir = (lIndex%10+1)/((lIndex%2) ? -2 : 2);

  const int t1 = abs(edgeDir);   // Tangent direction normal to the patch edge
  const int t2 = 3-abs(edgeDir); // Tangent direction along the patch edge

  std::array<Vector,2> gpar;
  for (int d = 0; d < 2; d++)
    if (-1-d == edgeDir)
    {
      gpar[d].resize(nGP);
      gpar[d].fill(d == 0 ? lrspline->startparam(0) : lrspline->startparam(1));
    }
    else if (1+d == edgeDir)
    {
      gpar[d].resize(nGP);
      gpar[d].fill(d == 0 ? lrspline->endparam(0) : lrspline->endparam(1));
    }

  // Extract the Neumann order flag (1 or higher) for the integrand
  integrand.setNeumannOrder(1 + lIndex/10);

  std::map<char,size_t>::const_iterator iit = firstBp.find(lIndex%10);
  size_t firstp = iit == firstBp.end() ? 0 : iit->second;

  BasisValues bfs(m_basis.size() + separateGeometry);
  Matrix Xnod, Jac;
  double param[3] = { 0.0, 0.0, 0.0 };
  Vec4   X(param,time.t);
  Vec3   normal;


  // === Assembly loop over all elements on the patch edge =====================

  int iel = 0;
  for (const LR::Element* el1 : m_basis[itgBasis-1]->getAllElements())
  {
    ++iel;

    if (!this->isElementInPartition(iel-1))
      continue;

    // Skip elements that are not on current boundary edge
    bool skipMe = false;
    switch (edgeDir)
    {
      case -1: if (el1->umin() != m_basis[itgBasis-1]->startparam(0)) skipMe = true; break;
      case  1: if (el1->umax() != m_basis[itgBasis-1]->endparam(0)  ) skipMe = true; break;
      case -2: if (el1->vmin() != m_basis[itgBasis-1]->startparam(1)) skipMe = true; break;
      case  2: if (el1->vmax() != m_basis[itgBasis-1]->endparam(1)  ) skipMe = true; break;
    }
    if (skipMe) continue;

    std::vector<int>    els;
    std::vector<size_t> elem_sizes;
    this->getElementsAt(el1->midpoint(),els,&elem_sizes);

    MxFiniteElement fe(elem_sizes,firstp);

    int geoEl = els[itgBasis-1]-1;
    fe.idx = firstEl + geoEl;
    fe.iel = MLGE[geoEl];
    fe.xi = fe.eta = edgeDir < 0 ? -1.0 : 1.0;
    firstp += nGP; // Global integration point counter

    // Get element edge length in the parameter space
    double dS = 0.5*this->getParametricLength(1+geoEl,t2);
    if (dS < 0.0) return false; // topology error (probably logic error)

    // Set up control point coordinates for current element
    if (!this->getElementCoordinates(Xnod,1+geoEl))
      return false;

    if (integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS)
      fe.h = this->getElementCorners(1+geoEl,fe.XC);

    // Initialize element quantities
    LocalIntegral* A = integrand.getLocalIntegral(elem_sizes,fe.iel,true);
    if (!integrand.initElementBou(MNPC[geoEl],elem_sizes,nb,*A))
    {
      A->destruct();
      return false;
    }

    // Get integration gauss points over this element
    this->getGaussPointParameters(gpar[t2-1],t2-1,nGP,1+geoEl,xg);


    // --- Integration loop over all Gauss points along the edge ---------------

    bool ok = true;
    for (int i = 0; i < nGP; i++, fe.iGP++)
    {
      // Local element coordinates and parameter values
      // of current integration point
      if (t1 == 2)
        fe.xi = xg[i];
      else
        fe.eta = xg[i];
      fe.u = param[0] = gpar[0][i];
      fe.v = param[1] = gpar[1][i];

      std::vector<Go::BasisDerivsSf> splinex(m_basis.size());
      if (separateGeometry) {
        if (piolaMapping) {
          Go::BasisDerivsSf2 splineg;
          this->computeBasis(fe.u,fe.v,splineg,els.back()-1,geo);
          SplineUtils::extractBasis(splineg,bfs.back().N,
                                    bfs.back().dNdu,bfs.back().d2Ndu2);
        } else {
          Go::BasisDerivsSf splineg;
          this->computeBasis(fe.u,fe.v,splineg,els.back()-1,geo);
          SplineUtils::extractBasis(splineg,bfs.back().N,bfs.back().dNdu);
        }
      }

      // Evaluate basis function derivatives at current integration points
      for (size_t b = 0; b < m_basis.size(); ++b) {
        this->computeBasis(fe.u, fe.v, splinex[b], els[b]-1, this->getBasis(b+1));
        SplineUtils::extractBasis(splinex[b],fe.basis(b+1),bfs[b].dNdu);
      }

      // Compute Jacobian inverse of the coordinate mapping and
      // basis function derivatives w.r.t. Cartesian coordinates
      const double detJ = fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2);
      if (detJ < 0.0)
        ok = false;
      else if (piolaMapping) {
        const double dS_ip = fe.detJxW;
        fe.detJxW = detJ;
        fe.piolaMapping(Jac,Xnod,bfs,
                        piolaType & Integrand::CONTRAVARIANT,
                        piolaType & Integrand::COVARIANT);
        fe.detJxW = dS_ip;
      }

      if (edgeDir < 0)
        normal *= -1.0;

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


std::vector<size_t> ASMu2Dmx::getElementSizes (int iel) const
{
  const LR::LRSplineSurface* itg = this->getBasis(ASM::INTEGRATION_BASIS);
  if (!itg || iel < 1 || iel > itg->nElements())
    return {};

  // The bases are meshed each on their own, so which element of each of them
  // holds this one is asked for rather than assumed to have the same number
  std::vector<int> els;
  std::vector<size_t> sizes;
  this->getElementsAt(itg->getElement(iel-1)->midpoint(),els,&sizes);

  return sizes;
}


double ASMu2Dmx::evalBoundaryPoint (int iel, short int lIndex,
                                    double s, double,
                                    MxFiniteElement& fe, Matrix& Xnod,
                                    Matrix& Jac, Vec3& normal, Vec3& X,
                                    int piola) const
{
  const LR::LRSplineSurface* itg = this->getBasis(ASM::INTEGRATION_BASIS);
  if (!itg || iel < 1 || iel > itg->nElements())
    return -1.0;

  // A div-compatible pair has a geometry of its own, apart from the bases
  // the fields are on, and it goes last of the ones the mapping is built
  // from -- the Piola mapping reads it off the back of them, and needs its
  // second derivatives where the others need only their first.
  const LR::LRSplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != itg;

  // Find the parametric direction of the edge normal {-2,-1, 1, 2}
  const int edgeDir = (lIndex%10+1)/((lIndex%2) ? -2 : 2);
  const int t1 = abs(edgeDir);   // Tangent direction normal to the edge
  const int t2 = 3-abs(edgeDir); // Tangent direction along the edge

  // Where the point is in the parameters of this patch. The edge runs along
  // t2, and the element lies against the patch boundary in t1.
  const LR::Element* el = itg->getElement(iel-1);
  const double p0 = t2 == 1 ? el->umin() : el->vmin();
  const double p1 = t2 == 1 ? el->umax() : el->vmax();
  const double par = p0 + s*(p1-p0);

  fe.u = t1 == 1 ? (edgeDir < 0 ? el->umin() : el->umax()) : par;
  fe.v = t1 == 1 ? par : (edgeDir < 0 ? el->vmin() : el->vmax());

  if (!this->getElementCoordinates(Xnod,iel))
    return -1.0;

  // The point is on the edge of this element, so which of the elements
  // meeting there each basis is taken from has to be said, and the midpoint
  // of the one being integrated over is what says it
  std::vector<int> els;
  this->getElementsAt(el->midpoint(),els);

  BasisValues bfs(m_basis.size() + separateGeometry);
  for (size_t b = 0; b < m_basis.size(); b++)
  {
    Go::BasisDerivsSf spline;
    this->computeBasis(fe.u,fe.v,spline,els[b]-1,this->getBasis(b+1));
    SplineUtils::extractBasis(spline,fe.basis(b+1),bfs[b].dNdu);
  }

  if (separateGeometry)
  {
    if (piola)
    {
      Go::BasisDerivsSf2 spline;
      this->computeBasis(fe.u,fe.v,spline,els.back()-1,geo);
      SplineUtils::extractBasis(spline,bfs.back().N,
                                bfs.back().dNdu,bfs.back().d2Ndu2);
    }
    else
    {
      Go::BasisDerivsSf spline;
      this->computeBasis(fe.u,fe.v,spline,els.back()-1,geo);
      SplineUtils::extractBasis(spline,bfs.back().N,bfs.back().dNdu);
    }
  }

  const double detJ = fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2);
  if (detJ < 0.0)
    return detJ;

  if (piola)
  {
    // detJxW is the edge dilation here, whereas piolaMapping needs the
    // determinant of the geometry mapping. Swap it in for the call.
    const double dS = fe.detJxW;
    fe.detJxW = detJ;
    fe.piolaMapping(Jac,Xnod,bfs,
                    piola & Integrand::CONTRAVARIANT,
                    piola & Integrand::COVARIANT);
    fe.detJxW = dS;
  }

  if (edgeDir < 0)
    normal *= -1.0;

  // The coordinates go with the geometry, which is a basis of its own here
  X = Xnod * (separateGeometry ? bfs.back().N : fe.basis(itgBasis));

  // The Jacobian leaves the edge dilation behind, in the parameters of this
  // patch. Against an arc parameter it is the length of the edge itself.
  fe.detJxW *= p1-p0;

  return fe.detJxW;
}


bool ASMu2Dmx::integrate (Integrand& integrand,
                          GlobalIntegral& glInt,
                          const TimeDomain& time,
                          const ASM::InterfaceChecker& iChkgen)
{
  if (m_basis.empty()) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  if (!(integrand.getIntegrandType() & Integrand::INTERFACE_TERMS))
    return true; // No interface terms

  if (this->getBasis(ASM::GEOMETRY_BASIS) != lrspline.get()) {
    std::cerr <<" *** Jump integration not implemented for a separate geometry basis."
              << std::endl;
    return false;
  }

  PROFILE2("ASMu2Dmx::integrate(J)");

  const ASMu2D::InterfaceChecker& iChk =
                          static_cast<const ASMu2D::InterfaceChecker&>(iChkgen);

  // Get Gaussian quadrature points and weights
  int nGP = integrand.getBouIntegrationPoints(nGauss);
  const double* xg = GaussQuadrature::getCoord(nGP);
  const double* wg = GaussQuadrature::getWeight(nGP);
  if (!xg || !wg) return false;

  const size_t nB = m_basis.size();

  Matrix   Xnod, Jac;
  Vec4     X(nullptr,time.t);
  Vec3     normal;

  int iel = 0;
  for (const LR::Element* el1 : m_basis.front()->getAllElements())
  {
    short int status = iChk.hasContribution(++iel);
    if (!status) continue; // no interface contributions for this element

    if (!this->isElementInPartition(iel-1))
      continue;

    std::vector<int>    els;
    std::vector<size_t> elem_sizes;
    this->getElementsAt(el1->midpoint(),els,&elem_sizes);
    // Replace first entry by hosting element
    els.front()        = iel;
    elem_sizes.front() = el1->nBasisFunctions();

    // Set up control point coordinates for current element
    if (!this->getElementCoordinates(Xnod,els[itgBasis-1]))
      return false;

    LocalIntegral* A = integrand.getLocalIntegral(elem_sizes, iel);
    if (!integrand.initElement(MNPC[els[itgBasis-1]-1],elem_sizes,nb,*A))
    {
      A->destruct();
      return false;
    }
    size_t origSize = A->vec.size();

    int bit = 8;
    bool ok = true;
    for (int iedge = 4; iedge > 0 && status > 0; iedge--, bit /= 2) {
      if (status & bit) {
        const int edgeDir = (iedge+1)/((iedge%2) ? -2 : 2);
        const int t1 = abs(edgeDir);   // Tangent direction normal to the edge
        const int t2 = 3-abs(edgeDir); // Tangent direction along the edge

        // Set up parameters
        double u1 = iedge != 2 ? el1->umin() : el1->umax();
        double v1 = iedge <  4 ? el1->vmin() : el1->vmax();
        double u2(u1);
        double v2(v1);
        const double epsilon = 1e-8;
        double epsu = 0.0, epsv = 0.0;
        if (iedge == 1)
          epsu = epsilon;
        if (iedge == 2)
          epsu = -epsilon;
        if (iedge == 3)
          epsv = epsilon;
        if (iedge == 4)
          epsv = -epsilon;

        std::vector<double> intersections = iChk.getIntersections(iel, iedge);
        for (size_t i = 0; i < intersections.size() && ok; ++i) {
          if (iedge == 1 || iedge == 2)
            v2 = intersections[i];
          else
            u2 = intersections[i];

          int el_neigh = this->getBasis(1)->getElementContaining({u1-epsu,v1-epsv})+1;
          const LR::Element* el2 = m_basis.front()->getElement(el_neigh-1);
          std::vector<int>    els2;
          std::vector<size_t> elem_sizes2;
          this->getElementsAt(el2->midpoint(),els2,&elem_sizes2);
          els2.front()        = el_neigh;
          elem_sizes2.front() = el2->nBasisFunctions();

          LocalIntegral* A_neigh = integrand.getLocalIntegral(elem_sizes2, el_neigh);
          ok = integrand.initElement(MNPC[els2[itgBasis-1]-1],
                                     elem_sizes2,nb,*A_neigh);

          // Element sizes for both elements
          std::vector<size_t> elem_sizes3(elem_sizes);
          std::copy(elem_sizes2.begin(), elem_sizes2.end(),
                    std::back_inserter(elem_sizes3));

          MxFiniteElement fe(elem_sizes3);
          fe.h = this->getElementCorners(els2[itgBasis-1], fe.XC);

          if (!A_neigh->vec.empty()) {
            A->vec.resize(origSize+A_neigh->vec.size());
            std::copy(A_neigh->vec.begin(), A_neigh->vec.end(),
                      A->vec.begin()+origSize);
          }
          A_neigh->destruct();

          double dS = (iedge == 1 || iedge == 2) ? v2 - v1 : u2 - u1;

          std::array<Vector,2> gpar;
          if (iedge == 1 || iedge == 2) {
            gpar[0].resize(nGauss);
            gpar[0].fill(u1);
            gpar[1].resize(nGauss);
            for (int i = 0; i < nGauss; ++i)
              gpar[1][i] = 0.5*((v2-v1)*xg[i] + v2 + v1);
          } else {
            gpar[0].resize(nGauss);
            for (int i = 0; i < nGauss; ++i)
              gpar[0][i] = 0.5*((u2-u1)*xg[i] + u2 + u1);
            gpar[1].resize(nGauss);
            gpar[1].fill(v1);
          }
          Matrix Xnod2, Jac2;
          ok &= this->getElementCoordinates(Xnod2,els2[itgBasis-1]);

          for (int g = 0; g < nGP; g++, ++fe.iGP)
          {
            // Local element coordinates and parameter values
            // of current integration point
            fe.xi = xg[g];
            fe.eta = xg[g];
            fe.u = gpar[0][g];
            fe.v = gpar[1][g];

            // Evaluate basis function derivatives at current integration points
            BasisValues bfs(2*nB);
            for (size_t b = 0; b < nB; b++) {
              Go::BasisDerivsSf spline;
              this->computeBasis(fe.u+epsu,fe.v+epsv,spline,els[b]-1,m_basis[b].get());
              SplineUtils::extractBasis(spline,fe.basis(b+1),bfs[b].dNdu);
              this->computeBasis(fe.u-epsu,fe.v-epsv,spline,els2[b]-1,m_basis[b].get());
              SplineUtils::extractBasis(spline,fe.basis(nB+b+1),bfs[nB+b].dNdu);
            }

            // Compute basis function derivatives and the edge normal
            if (fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2,nB,&Xnod2) < 0.0)
              ok = false;

            if (edgeDir < 0)
              normal *= -1.0;

            // Cartesian coordinates of current integration point
            X.assign(Xnod * fe.basis(itgBasis));

            // Integration point weight
            fe.detJxW *= 0.5*dS*wg[g];
            if (integrand.isAxiSymmetric())
              fe.detJxW *= 2.0*M_PI*X.x;

            // Evaluate the integrand and accumulate element contributions
            if (ok && !integrand.evalIntMx(*A,fe,time,X,normal))
              ok = false;
          }

          if (iedge == 1 || iedge == 2)
            v1 = v2;
          else
            u1 = u2;
        }
      }
    }

    // Finalize the element quantities
    if (ok && !integrand.finalizeElement(*A,FiniteElement(),time))
      ok = false;

    // Assembly of global system integral
    if (ok && !glInt.assemble(A,els[itgBasis-1]))
      ok = false;

    A->destruct();

    if (!ok) return false;
  }

  return true;
}


bool ASMu2Dmx::evalSolution (Matrix& sField, const Vector& locSol,
                             const RealArray* gpar, bool,
                             int deriv, int nf) const
{
  size_t nPoints = gpar[0].size();
  if (nPoints != gpar[1].size())
    return false;

  Go::BasisPtsSf spline;

  std::vector<size_t> nc(nfx.size(), 0);
  if (nf)
    nc[0] = nf;
  else
    std::copy(nfx.begin(), nfx.end(), nc.begin());

  // Evaluate the primary solution field at each point
  sField.resize(std::accumulate(nc.begin(), nc.end(), 0), nPoints);
  for (size_t i = 0; i < nPoints; i++)
  {
    std::vector<int> els;
    this->getElementsAt({gpar[0][i],gpar[1][i]},els);
    RealArray Ztmp;
    const double* locPtr = locSol.ptr();
    for (size_t j = 0; j < m_basis.size(); ++j) {
      if (nc[j] == 0)
        continue;

      const LR::Element* el = m_basis[j]->getElement(els[j]-1);

      // Evaluate basis function values/derivatives at current parametric point
      // and multiply with control point values to get the point-wise solution
      this->computeBasis(gpar[0][i],gpar[1][i],spline,els[j]-1,m_basis[j].get());

      Matrix val1(nc[j], spline.basisValues.size());
      size_t col = 0;
      for (LR::Basisfunction* b : el->support())
        val1.fillColumn(++col, locPtr+b->getId()*nc[j]);
      Vector Ytmp;
      val1.multiply(spline.basisValues,Ytmp);
      Ztmp.insert(Ztmp.end(),Ytmp.begin(),Ytmp.end());
      locPtr += nb[j]*nc[j];
    }

    sField.fillColumn(i+1, Ztmp);
  }

  return true;
}


bool ASMu2Dmx::evalSolutionPiola (Matrix& sField, const Vector& locSol,
                                  const RealArray* gpar, bool,
                                  bool includeUnmapped) const
{
  size_t nPoints = gpar[0].size();
  if (nPoints != gpar[1].size())
    return false;

  if (std::any_of(nfx.begin(), nfx.begin() + 2,
                  [](const unsigned char in) { return in > 1; })) {
    std::cerr << "*** ASMu2Dmx::evalSolution: Piola mapping requires "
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
    std::cerr << "*** ASMu2Dmx::evalSolutionPiola: Unexpected solution size ("
              << locSol.size() << "), expected " << len;
    if (!includeUnmapped && lenAll != len)
      std::cerr << " or " << lenAll;
    std::cerr << std::endl;
    return false;
  }
  const size_t nBasis = includeUnmapped ? nfx.size() : 2;

  const LR::LRSplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);

  Go::BasisPtsSf spline;

  // Evaluate the primary solution field at each point
  sField.resize(nFields, nPoints);
  for (size_t i = 0; i < nPoints; i++)
  {
    std::vector<int>    els;
    std::vector<size_t> elem_size;
    this->getElementsAt({gpar[0][i],gpar[1][i]},els,&elem_size);
    const double* locPtr = locSol.ptr();
    Vectors coefs(nfx.size());
    MxFiniteElement fe(elem_size);
    for (size_t j = 0; j < nBasis; ++j)
    {
      const LR::Element* el = m_basis[j]->getElement(els[j]-1);

      // Evaluate basis function values/derivatives at current parametric point
      // and multiply with control point values to get the point-wise solution
      this->computeBasis(gpar[0][i],gpar[1][i],spline,els[j]-1,m_basis[j].get());
      Vector val1(spline.basisValues.size());
      size_t r = 1;
      if (j < 2) {
        coefs[j].resize(spline.basisValues.size());
        for (const LR::Basisfunction* b : el->support())
          coefs[j](r++) = *(locPtr + b->getId());
        fe.basis(j+1) = spline.basisValues;
        locPtr += nb[j];
      } else {
        coefs[j].resize(spline.basisValues.size() * nfx[j]);
        for (const LR::Basisfunction* b : el->support())
          for (size_t n = 0; n < nfx[j]; ++n)
            coefs[j](r++) = *(locPtr + b->getId()*nfx[j] + n);
        fe.basis(j+1) = spline.basisValues;
        locPtr += nfx[j] * nb[j];
      }
    }
    Go::BasisDerivsSf splineg;
    this->computeBasis(gpar[0][i],gpar[1][i],splineg,els.back()-1,geo);
    BasisFunctionVals bf;
    Matrix Xnod;
    SplineUtils::extractBasis(splineg, bf.N, bf.dNdu);
    this->getElementCoordinates(Xnod,els[itgBasis-1]);
    Matrix J;
    J.multiply(Xnod, bf.dNdu);
    // A curl-compatible space is mapped covariantly, others contravariantly
    const Matrix* P = &fe.P_contra.N;
    if (ASMmxBase::Type == ASMmxBase::CURL_COMPATIBLE) {
      Matrix Ji(J);
      Ji.inverse();
      fe.covariantPiolaBasis(Ji);
      P = &fe.P_co.N;
    }
    else
      fe.piolaBasis(J.det(), J);
    coefs.front().push_back(coefs[1].begin(), coefs[1].end());
    Vector Ytmp;
    P->multiply(coefs.front(), Ytmp);
    if (includeUnmapped)
      for (size_t b = 2; b < nfx.size(); ++b)
        for (size_t n = 0; n < nfx[b]; ++n)
          Ytmp.push_back(coefs[b].dot(fe.basis(b+1), n, nfx[b]));
    sField.fillColumn(1+i,Ytmp);
  }

  return true;
}


bool ASMu2Dmx::evalSolution (Matrix& sField, const IntegrandBase& integrand,
                             const RealArray* gpar, bool) const
{
#ifdef SP_DEBUG
  std::cout <<"ASMu2Dmx::evalSolution(Matrix&,const IntegrandBase&,const RealArray*,bool)\n";
#endif

  const LR::LRSplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != lrspline.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  const bool piolaMapping = piolaType != 0;

  sField.resize(0,0);

  // TODO: investigate the possibility of doing "regular" refinement by
  //       uniform tesselation grid and ignoring LR mesh lines

  size_t nPoints = gpar[0].size();
  bool use2ndDer = integrand.getIntegrandType() & Integrand::SECOND_DERIVATIVES;
  if (nPoints != gpar[1].size())
    return false;

  Matrix   Jac, Xnod;
  Matrix3D Hess;
  double   param[3] = { 0.0, 0.0, 0.0 };
  Vec4     X(param,integrand.getTimeLevel());

  // Evaluate the secondary solution field at each point
  for (size_t i = 0; i < nPoints; i++)
  {
    // Fetch element containing evaluation point
    // sadly, points are not always ordered in the same way as the elements
    std::vector<int>    els;
    std::vector<size_t> elem_sizes;
    this->getElementsAt({gpar[0][i],gpar[1][i]},els,&elem_sizes);

    // Evaluate the basis functions at current parametric point
    MxFiniteElement fe(elem_sizes,firstIp+i);
    BasisValues     bfs(m_basis.size() + separateGeometry);

    if (use2ndDer)
      for (size_t b = 0; b < m_basis.size(); ++b) {
        Go::BasisDerivsSf2 spline;
        this->computeBasis(gpar[0][i],gpar[1][i],spline,els[b]-1,m_basis[b].get());
        SplineUtils::extractBasis(spline, fe.basis(b+1),
                                  bfs[b].dNdu,bfs[b].d2Ndu2);
      }
    else
      for (size_t b = 0; b < m_basis.size(); ++b) {
        Go::BasisDerivsSf spline;
        this->computeBasis(gpar[0][i],gpar[1][i],spline,els[b]-1,m_basis[b].get());
        SplineUtils::extractBasis(spline,fe.basis(b+1),bfs[b].dNdu);
      }

    if (separateGeometry) {
      if (piolaMapping) {
        Go::BasisDerivsSf2 spline;
        this->computeBasis(gpar[0][i],gpar[1][i],spline,els.back()-1,geo);
        SplineUtils::extractBasis(spline,bfs.back().N,bfs.back().dNdu,bfs.back().d2Ndu2);
      } else {
        Go::BasisDerivsSf spline;
        this->computeBasis(gpar[0][i],gpar[1][i],spline,els.back()-1,geo);
        SplineUtils::extractBasis(spline,bfs.back().N,bfs.back().dNdu);
      }
    }

    // Set up control point (nodal) coordinates for current element
    if (!this->getElementCoordinates(Xnod,els[itgBasis-1]))
      return false;

    // Compute Jacobian inverse of the coordinate mapping and
    // basis function derivatives w.r.t. Cartesian coordinates
    if (!fe.Jacobian(Jac,Xnod,itgBasis,bfs))
      continue; // skip singular points

    if (piolaMapping)
      fe.piolaMapping(Jac,Xnod,bfs,
                      piolaType & Integrand::CONTRAVARIANT,
                      piolaType & Integrand::COVARIANT);

    // Compute Hessian of coordinate mapping and 2nd order derivatives
    if (use2ndDer && !fe.Hessian(Hess,Jac,Xnod,itgBasis,bfs))
      return false;

    // Cartesian coordinates of current integration point
    fe.u = param[0] = gpar[0][i];
    fe.v = param[1] = gpar[1][i];
    X.assign(Xnod * (separateGeometry ? bfs.back().N : fe.basis(itgBasis)));

    // Now evaluate the solution field
    Vector solPt;
    if (!integrand.evalSol(solPt,fe,X,MNPC[els[itgBasis-1]-1],elem_sizes,nb))
      return false;
    else if (sField.empty())
      sField.resize(solPt.size(),nPoints,true);

    sField.fillColumn(1+i,solPt);
  }

  return true;
}


bool ASMu2Dmx::refine (const LR::RefineData& prm, Vectors& sol)
{
  if (shareFE)
    return true;

  if (prm.errors.empty() && prm.elements.empty())
    return true;

  for (Vector& solvec : sol)
    for (size_t j = 0; j < m_basis.size(); j++) {
      Vector bVec;
      this->extractNodeVec(solvec, bVec, 0, j+1);
      if (ASMmxBase::Type != ASMmxBase::SUBGRID || j > 0)
        LR::extendControlPoints(m_basis[j].get(), bVec, nfx[j]);
    }

  if (doRefine(prm, this->getBasis(ASM::REFINEMENT_BASIS))) {
    size_t mult2b = m_basis.size();
    if (ASMmxBase::Type == REDUCED_CONT_RAISE_BASIS1)
      mult2b = 0;
    else if (ASMmxBase::Type == REDUCED_CONT_RAISE_BASIS2)
      mult2b = 1;
    for (size_t j = 0; j < m_basis.size(); ++j)
      if (refB != m_basis[j])
        this->copyRefinement(m_basis[j].get(), j == mult2b ? 2 : 1);

    // Uniformly refine to find basis 1
    if (ASMmxBase::Type == ASMmxBase::SUBGRID) {
      m_basis[0].reset(this->getBasis(ASM::REFINEMENT_BASIS)->copy());
      projB = m_basis.front();
      size_t nFunc = refB->nBasisFunctions();
      IntVec elems(nFunc);
      std::iota(elems.begin(),elems.end(),0);
      m_basis[0]->refineBasisFunction(elems);
    }

    if (projB2)
      projB2->generateIDs();

    size_t len = 0;
    for (size_t j = 0; j< m_basis.size(); ++j) {
      m_basis[j]->generateIDs();
      nb[j] = m_basis[j]->nBasisFunctions();
      len += nfx[j]*nb[j];
    }

    // The control points of each basis carry the nodal values of every
    // solution vector, appended one vector after the other, so they are taken
    // off in the reverse order. The offset is the one within a vector, the
    // bases following each other there, and starts afresh for each of them.
    for (int i = sol.size()-1; i >= 0; i--)
      for (size_t j = 0, ofs = 0; j < m_basis.size(); ++j) {
        sol[i].resize(len);
        if ((ASMmxBase::Type != ASMmxBase::SUBGRID || j > 0) &&
            !LR::contractControlPoints(m_basis[j].get(), sol[i], nfx[j], ofs))
          return false;
        ofs += nfx[j]*nb[j];
      }

  #ifdef SP_DEBUG
    std::cout <<"Refined mesh: ";
    for (const SplinePtr& it : m_basis)
      std::cout << it->nElements() <<" ";
    std::cout <<"elements ";
    for (const SplinePtr& it : m_basis)
      std::cout << it->nBasisFunctions() <<" ";
    std::cout <<"nodes."<< std::endl;
    std::cout << "Projection basis: "
              << projB->nElements() << " elements "
              << projB->nBasisFunctions() << " nodes" << std::endl;
    std::cout << "Refinement basis: "
              << refB->nElements() << " elements "
              << refB->nBasisFunctions() << " nodes" << std::endl;
  #endif

    return true;
  }

  return false;
}


Vec3 ASMu2Dmx::getCoord (size_t inod) const
{
  size_t b = 0;
  size_t nbb = 0;
  while (b < nb.size() && nbb+nb[b] < inod)
    nbb += nb[b++];
  ++b;

  const LR::Basisfunction* basis = this->getBasis(b)->getBasisfunction(inod-nbb-1);
  if (!basis) {
    std::cerr << "Asked to get coordinate for node " << inod
              << ", but only have " << this->getBasis(b)->nBasisFunctions()
              << " nodes in basis " << b << std::endl;
    return Vec3();
  }
  return Vec3(&(*basis->cp()),nsd);
}


void ASMu2Dmx::generateThreadGroups (const Integrand& integrand, bool silence,
                                     bool ignoreGlobalLM)
{
  int p1 = 0;
  if (ASMmxBase::compatibleSpace())
    threadBasis = this->getBasis(3);
  else
    for (size_t i = 1; i <= m_basis.size(); ++i)
      if (this->getBasis(i)->order(0) > p1) {
        threadBasis = this->getBasis(i);
        p1 = threadBasis->order(0);
      }

  std::vector<LR::LRSpline*> secConstraint;
  if (ASMmxBase::Type == ASMmxBase::SUBGRID ||
      ASMmxBase::Type == REDUCED_CONT_RAISE_BASIS1) {
    secConstraint = {this->getBasis(2)};
    if (ASMmxBase::includeExtra)
      secConstraint.push_back(this->getBasis(3));
  } if (ASMmxBase::Type == REDUCED_CONT_RAISE_BASIS2)
    secConstraint = {this->getBasis(1)};
  if (ASMmxBase::compatibleSpace()) {
    secConstraint = {this->getBasis(1), this->getBasis(2)};
    if (ASMmxBase::includeExtra)
      secConstraint.push_back(this->getBasis(4));
  }

  LR::generateThreadGroups(threadGroups,threadBasis,secConstraint);
  LR::generateThreadGroups(projThreadGroups,projB.get());
  if (projB2)
    LR::generateThreadGroups(proj2ThreadGroups,projB2.get());

  std::vector<const LR::LRSpline*> bases;
  for (const SplinePtr& basis : m_basis)
    bases.push_back(basis.get());

  if (silence || threadGroups[0].size() < 2) return;

  this->checkThreadGroups(threadGroups[0], bases, threadBasis);

  IFEM::cout <<"\nMultiple threads are utilized during element assembly.";
#ifdef SP_DEBUG
  for (size_t i = 0; i < threadGroups[0].size(); i++)
    IFEM::cout <<"\n Color "<< i+1 <<": "
               << threadGroups[0][i].size() <<" elements";
  IFEM::cout << std::endl;
#else
  threadGroups.analyzeUnstruct();
#endif
}


bool ASMu2Dmx::connectPatch (int edge, ASM2D& neighbor, int nedge, bool revers,
                             int basis, bool coordCheck, int thick)
{
  ASMu2Dmx* neighMx = dynamic_cast<ASMu2Dmx*>(&neighbor);
  if (!neighMx) return false;

  for (size_t i = 1; i <= m_basis.size(); ++i)
    if (basis == 0 ? this->isContinuousBasis(i)
                   : i == static_cast<size_t>(basis))
      if (!this->connectBasis(edge,*neighMx,nedge,revers,i,0,0,coordCheck,thick))
        return false;

  this->addNeighbor(neighMx);
  return true;
}


void ASMu2Dmx::getBoundaryNodes (int lIndex, IntVec& nodes, int basis,
                                 int thick, int orient, bool local) const
{
  if (basis > 0)
    this->ASMu2D::getBoundaryNodes(lIndex, nodes, basis, thick, orient, local);
  else
    for (size_t b = 1; b <= this->getNoBasis(); ++b)
      this->ASMu2D::getBoundaryNodes(lIndex, nodes, b, thick, orient, local);
}


void ASMu2Dmx::remapErrors (RealArray& errors,
                            const RealArray& origErr, bool elemErrors) const
{
  const LR::LRSplineSurface* geo = this->getBasis(ASMmxBase::itgBasis);
  for (const LR::Element* elm : geo->getAllElements()) {
    int rEl = refB->getElementContaining(elm->midpoint());
    if (elemErrors)
      errors[rEl] += origErr[elm->getId()];
    else
      for (LR::Basisfunction* b : refB->getElement(rEl)->support())
        errors[b->getId()] += origErr[elm->getId()];
  }
}


size_t ASMu2Dmx::getNoRefineNodes() const
{
  return refB->nBasisFunctions();
}


size_t ASMu2Dmx::getNoRefineElms() const
{
  return refB->nElements();
}


void ASMu2Dmx::storeMesh (const std::string& fName, int fType) const
{
  auto&& writeBasis = [fName,fType,this](std::shared_ptr<LR::LRSplineSurface> patch,
                                         const std::string& tag)
  {
    std::string fileName = "_patch_" + tag + "_" + fName + ".eps";
    if (fType%2) {
      std::ofstream meshFile("param"+fileName);
      patch->writePostscriptMesh(meshFile);
    }
    if ((fType/2)%2) {
      std::ofstream meshFile("physical"+fileName);
      if (is_rational)
        const_cast<ASMu2Dmx*>(this)->writePostscriptElementsNurbs(patch, meshFile);
      else
        patch->writePostscriptElements(meshFile);
    }
    if ((fType/4)%2) {
      std::ofstream meshFile("param_dot"+fileName);
      patch->writePostscriptElements(meshFile);
    }
    if ((fType/8)%2) {
      std::ofstream meshFile("physical_dot"+fileName);
      if (is_rational)
        const_cast<ASMu2Dmx*>(this)->writePostscriptMeshWithControlPointsNurbs(patch, meshFile);
      else
        patch->writePostscriptMeshWithControlPoints(meshFile);
    }
  };

  std::string btag("basis1");
  for (const SplinePtr& patch : m_basis)
  {
    writeBasis(patch, btag);
    ++btag.back();
  }
  writeBasis(std::static_pointer_cast<LR::LRSplineSurface>(projB), "proj");
  writeBasis(std::static_pointer_cast<LR::LRSplineSurface>(refB), "ref");
}


void ASMu2Dmx::getElementsAt (const RealArray& param,
                              std::vector<int>& elms,
                              std::vector<size_t>* sizes) const
{
  elms.clear();
  elms.reserve(m_basis.size());
  if (sizes) {
    sizes->clear();
    sizes->reserve(m_basis.size());
  }
  for (const SplinePtr& basis : m_basis)
  {
    int iel = basis->getElementContaining(param);
    elms.push_back(1+iel);
    if (sizes)
      sizes->push_back(basis->getElement(iel)->nBasisFunctions());
  }
  const LR::LRSplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  if (geo != lrspline.get())
    elms.push_back(1+geo->getElementContaining(param));
}


bool ASMu2Dmx::separateProjectionBasis () const
{
  return std::none_of(m_basis.begin(),
                      includeExtra ? m_basis.end()-1 : m_basis.end(),
                      [this](const SplinePtr& entry)
                      { return entry == projB; });
}


bool ASMu2Dmx::evaluate (const FunctionBase* func, RealArray& vec,
                       int basisNum, double time) const
{
  if (basisNum < 1 || basisNum > static_cast<int>(m_basis.size()))
  {
    std::cerr <<" *** ASMu2Dmx::evaluate: Invalid basis "<< basisNum
              <<", the patch has "<< m_basis.size() <<"."<< std::endl;
    return false;
  }

  // An integrand for the thread groups of the projection, which uses none
  class Projection : public IntegrandBase
  {
  public:
    explicit Projection(unsigned short int n) : IntegrandBase(n) {}
  };

  // A single-basis patch evaluating its basis as rational where this does
  class SingleBasis : public ASMu2D
  {
  public:
    SingleBasis(unsigned char n_s, unsigned char n_f, bool rational)
      : ASMu2D(n_s,n_f) { is_rational = rational; }
  };

  std::stringstream str;
  str << *m_basis[basisNum-1];
  SingleBasis pch(nsd,func->dim(),is_rational);
  // The temporary patch is not part of the model, so it must not advance
  // the global node and element counters
  const int oldNod = gNod, oldEl = gEl;
  const bool ok = pch.read(str) && pch.generateFEMTopology();
  gNod = oldNod;
  gEl = oldEl;
  if (!ok)
    return false;

  // The quadrature configured for this patch is used for the projection
  pch.setGauss(nGauss);
  static_cast<ASMbase&>(pch).generateThreadGroups(Projection(nsd),true,false);
  return pch.evaluate(func,vec,1,time);
}
