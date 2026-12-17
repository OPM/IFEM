// $Id$
//==============================================================================
//!
//! \file ASMu3Dmx.C
//!
//! \date Mar 8 2017
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Driver for assembly of unstructured 3D spline mixed FE models.
//!
//==============================================================================

#include "ASMu3Dmx.h"

#include "GoTools/trivariate/SplineVolume.h"

#include "LRSpline/LRSplineVolume.h"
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
#include <numeric>
#include <sstream>
#include <utility>


ASMu3Dmx::ASMu3Dmx (const CharVec& n_f)
  : ASMu3D(std::accumulate(n_f.begin(), n_f.end(), 0)), ASMmxBase(n_f)
{
  threadBasis = nullptr;
}


ASMu3Dmx::ASMu3Dmx (const ASMu3Dmx& patch, const CharVec& n_f)
  : ASMu3D(patch), ASMmxBase(n_f[0]==0?patch.nfx:n_f),
    m_basis(patch.m_basis)
{
  threadBasis = patch.threadBasis;
  nfx = patch.nfx;
  nb =  patch.nb;
}


const LR::LRSplineVolume* ASMu3Dmx::getBasis (int basis) const
{
  if (basis < 1)
    return this->ASMu3D::getBasis(basis);

  if (basis > static_cast<int>(m_basis.size()))
    return nullptr;

  return m_basis[basis-1].get();
}


LR::LRSplineVolume* ASMu3Dmx::getBasis (int basis)
{
  return const_cast<LR::LRSplineVolume*>(std::as_const(*this).getBasis(basis));
}


bool ASMu3Dmx::readBasis (std::istream& is, size_t basis)
{
  if (basis < 1 || basis > nfx.size())
    return false;

  if (m_basis.empty())
  {
    m_basis.resize(nfx.size());
    nb.resize(nfx.size(), 0);
  }

  m_basis[--basis] = std::make_shared<LR::LRSplineVolume>();
  is >> *m_basis[basis];
  nb[basis] = m_basis[basis]->nBasisFunctions();
  m_basis[basis]->generateIDs();

  return true;
}


void ASMu3Dmx::clear (bool retainGeometry)
{
  if (!retainGeometry) {
    // Erase the spline data
    for (SplinePtr& patch : m_basis)
      patch.reset();

    m_basis.clear();
  }

  // Erase the FE data
  this->ASMu3D::clear(retainGeometry);
}


size_t ASMu3Dmx::getNoNodes (int basis) const
{
  if (basis > (int)nb.size() || basis < 1)
    return this->ASMbase::getNoNodes(basis);

  return nb[basis-1];
}


unsigned char ASMu3Dmx::getNoFields (int basis) const
{
  if (basis > (int)m_basis.size() || basis < 0)
    basis = 0;

  if (basis == 0)
    return std::accumulate(nfx.begin(), nfx.end(), 0);

  return nfx[basis-1];
}


unsigned char ASMu3Dmx::getNodalDOFs (size_t inod) const
{
  if (this->isLMn(inod)) return nLag;
  size_t nbc=0;
  for (size_t i=0;i<nb.size();++i)
    if (inod <= (nbc+=nb[i]))
      return nfx[i];

  return nfx[0];
}


char ASMu3Dmx::getNodeType (size_t inod) const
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


void ASMu3Dmx::initMADOF (const int* sysMadof)
{
  this->initMx(MLGN,sysMadof);
}


void ASMu3Dmx::extractNodeVec (const RealArray& globRes, RealArray& nodeVec,
                               unsigned char, int basis) const
{
  this->extractNodeVecMx(globRes,nodeVec,basis);
}


bool ASMu3Dmx::injectNodeVec (const RealArray& nodeRes, RealArray& globRes,
                              unsigned char, int basis) const
{
  this->injectNodeVecMx(globRes,nodeRes,basis);
  return true;
}


bool ASMu3Dmx::getSolution (Matrix& sField, const Vector& locSol,
                            const IntVec& nodes) const
{
  return this->getSolutionMx(sField,locSol,nodes);
}


bool ASMu3Dmx::generateFEMTopology ()
{
  if (!myMLGN.empty())
    return true;

  if (m_basis.empty()) {
    if (ASMmxBase::compatibleSpace() &&
        (tensorspline->order(0) < 3 ||
         tensorspline->order(1) < 3 ||
         tensorspline->order(2) < 3)) {
      std::cerr << "*** Compatible spaces cannot use a linear geometry." << std::endl;
      return false;
    }
    VolumeVec vvec = ASMmxBase::establishBases(tensorspline, ASMmxBase::Type);
    for (size_t b = 0; b < vvec.size(); b++)
      m_basis.push_back(std::make_shared<LR::LRSplineVolume>(vvec[b].get()));

    std::unique_ptr<Go::SplineVolume> otherBasis;
    if (!ASMmxBase::compatibleSpace())
      otherBasis.reset(ASMmxBase::adjustBasis(*tensorspline,{SplineUtils::AdjustOp::Raise,
                                                             SplineUtils::AdjustOp::Raise,
                                                             SplineUtils::AdjustOp::Raise}));

    // we need to project on something that is not one of our bases
    if (!projB) {
      if (ASMmxBase::Type == ASMmxBase::REDUCED_CONT_RAISE_BASIS1 ||
          ASMmxBase::Type == ASMmxBase::REDUCED_CONT_RAISE_BASIS2)
        projB = std::make_shared<LR::LRSplineVolume>(otherBasis.get());
      else if (ASMmxBase::Type == ASMmxBase::SUBGRID)
        projB = m_basis.front();
      else if (ASMmxBase::compatibleSpace())
        projB = std::make_shared<LR::LRSplineVolume>(tensorspline);
      else // FULL_CONT_RAISE_BASISx
        projB = m_basis[2-ASMmxBase::itgBasis];
    }

    if (ASMmxBase::Type == ASMmxBase::SUBGRID) {
      projB2 = refB = std::make_shared<LR::LRSplineVolume>(otherBasis.get());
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
          m_basis.push_back(std::static_pointer_cast<LR::LRSplineVolume>(projB)); break;
        case ASMmxBase::SUBGRID:
          m_basis.push_back(std::static_pointer_cast<LR::LRSplineVolume>(projB2)); break;
        case FULL_CONT_RAISE_BASIS1: m_basis.push_back(m_basis[0]); break;
        case FULL_CONT_RAISE_BASIS2: m_basis.push_back(m_basis[1]); break;
        case NONE: break;
      }

    delete tensorspline;
    tensorspline = nullptr;
  }
  lrspline = m_basis[itgBasis-1];
  projB->generateIDs();
  projB->getElementContaining(projB->getElement(0)->midpoint()); // to force cache generation
  if (projB2) {
    projB2->generateIDs();
    projB2->getElementContaining(projB2->getElement(0)->midpoint()); // to force cache generation
  }

  nb.clear();
  nb.reserve(m_basis.size());
  for (const SplinePtr& it : m_basis) {
    nb.push_back(it->nBasisFunctions());
#ifdef SP_DEBUG
    std::cout <<"Basis "<< nb.size()
              <<":\nnumCoefs: "<< nb.back()
              <<"\norder: "<< it->order(0) <<" "<<
                              it->order(1) <<" "<< it->order(2) << std::endl;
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

  return true;
}


bool ASMu3Dmx::integrate (Integrand& integrand,
                          GlobalIntegral& glInt,
                          const TimeDomain& time)
{
  if (m_basis.empty()) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  PROFILE2("ASMu3Dmx::integrate(I)");

  if (integrand.getReducedIntegration(nGauss))
  {
    std::cerr <<" *** Reduced integration not available for mixed LR splines"
              << std::endl;
    return false;
  }

  bool use2ndDer = integrand.getIntegrandType() & Integrand::SECOND_DERIVATIVES;
  const bool separateGeometry = this->getBasis(ASM::GEOMETRY_BASIS) != lrspline.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  piola = piolaType != 0;

  if (myCache.empty()) {
    myCache.emplace_back(std::make_unique<BasisFunctionCache>(*this, ASMmxBase::Type != SUBGRID));
    const BasisFunctionCache& c = static_cast<const BasisFunctionCache&>(*myCache.front());
    for (size_t b = 2; b <= this->getNoBasis(); ++b)
      myCache.emplace_back(std::make_unique<BasisFunctionCache>(c,b));
    if (separateGeometry)
      myCache.emplace_back(std::make_unique<BasisFunctionCache>(c,ASM::GEOMETRY_BASIS));
  }

  for (std::unique_ptr<ASMu3D::BasisFunctionCache>& cache : myCache) {
    cache->setIntegrand(&integrand);
    cache->init(use2ndDer ||
                (piola && cache->basis == ASM::GEOMETRY_BASIS) ? 2 : 1);
  }

  ASMu3D::BasisFunctionCache& cache = *myCache.front();

  const std::array<int,3>& ng = cache.nGauss();
  const std::array<const double*,3>& xg = cache.coord();
  const std::array<const double*,3>& wg = cache.weight();

  ThreadGroups oneGroup;
  if (glInt.threadSafe())
    oneGroup.oneGroup(nel, myElms);
  const IntMat& group = glInt.threadSafe() ? oneGroup[0] : threadGroups[0];

  // === Assembly loop over all elements in the patch ==========================

  bool ok = true;
  for (size_t t = 0; t < group.size() && ok; t++)
#pragma omp parallel for schedule(static)
    for (size_t e = 0; e < group[t].size(); e++)
    {
      if (!ok)
        continue;

      std::vector<int>    els;
      std::vector<size_t> elem_sizes;
      this->getElementsAt(threadBasis->getElement(group[t][e])->midpoint(),els,&elem_sizes);

      MxFiniteElement fe(elem_sizes);
      Matrix   Xnod, Jac;
      Matrix3D Hess;
      double   dXidu[3];
      double   param[3] = { 0.0, 0.0, 0.0 };
      Vec4     X(param,time.t);

      int iEl = els[itgBasis-1]-1;
      fe.idx = firstEl + iEl;
      fe.iel = MLGE[iEl];

      const LR::Element* el = lrspline->getElement(iEl);

      // Get element volume in the parameter space
      double dV = 0.125*el->volume();

      // Set up control point (nodal) coordinates for current element
      if (!this->getElementCoordinates(Xnod,iEl+1))
      {
        ok = false;
        continue;
      }

      if (integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS)
        fe.h = this->getElementCorners(iEl+1, fe.XC);

      if (integrand.getIntegrandType() & Integrand::G_MATRIX)
        // Element size in parametric space
        for (int i = 0; i < 3; i++)
          dXidu[i] = el->getParmax(i) - el->getParmin(i);

      else if (integrand.getIntegrandType() & Integrand::AVERAGE)
      {
        // --- Compute average value of basis functions over the element -----

        Matrix dNdX;
        fe.Navg.resize(elem_sizes[0],true);
        double vol = 0.0;
        size_t jp = 0;
        for (int k = 0; k < ng[2]; k++)
          for (int j = 0; j < ng[1]; j++)
            for (int i = 0; i < ng[0]; i++, jp++)
            {
              // Fetch basis function derivatives at current integration point
              const BasisFunctionVals& bfs = myCache[itgBasis-1]->getVals(iEl,jp);

              // Compute Jacobian determinant of coordinate mapping
              // and multiply by weight of current integration point
              double detJac = utl::Jacobian(Jac,dNdX,Xnod,bfs.dNdu,false);
              double weight = dV*wg[0][i]*wg[1][j]*wg[2][k];

              // Numerical quadrature
              fe.Navg.add(bfs.N,detJac*weight);
              vol += detJac*weight;
        }

        // Divide by element volume
        fe.Navg /= vol;
      }

      else if (integrand.getIntegrandType() & Integrand::ELEMENT_CENTER)
      {
        // Compute the element center
        Go::Point X0;
        double u0 = 0.5*(el->getParmin(0) + el->getParmax(0));
        double v0 = 0.5*(el->getParmin(1) + el->getParmax(1));
        double w0 = 0.5*(el->getParmin(2) + el->getParmax(2));
        this->getBasis(itgBasis)->point(X0,u0,v0,w0);
        X.assign(SplineUtils::toVec3(X0));
      }

      // Initialize element quantities
      LocalIntegral* A = integrand.getLocalIntegral(elem_sizes,fe.iel);
      if (!integrand.initElement(MNPC[iEl],fe,elem_sizes,nb,*A))
      {
        A->destruct();
        ok = false;
        continue;
      }

      // --- Integration loop over all Gauss points in each direction ----------

      int jp = iEl*ng[0]*ng[1]*ng[2];
      fe.iGP = firstIp + jp; // Global integration point counter

      size_t ig = 0;
      for (int k = 0; k < ng[2]; k++)
        for (int j = 0; j < ng[1]; j++)
          for (int i = 0; i < ng[0]; i++, fe.iGP++, ig++)
          {
            // Local element coordinates of current integration point
            fe.xi   = xg[0][i];
            fe.eta  = xg[1][j];
            fe.zeta = xg[2][k];

            // Parameter values of current integration point
            fe.u = param[0] = cache.getParam(0,iEl,i);
            fe.v = param[1] = cache.getParam(1,iEl,j);
            fe.w = param[2] = cache.getParam(2,iEl,k);

            BasisValuesPtrs bfs(myCache.size());
            for (size_t b = 0; b < myCache.size(); ++b) {
              bfs[b] = &myCache[b]->getVals(iEl,ig);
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

            // Evaluate the integrand and accumulate element contributions
            fe.detJxW *= dV*wg[0][i]*wg[1][j]*wg[2][k];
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
    for (std::unique_ptr<ASMu3D::BasisFunctionCache>& cache : myCache)
      cache->clear();

  return ok;
}


bool ASMu3Dmx::integrate (Integrand& integrand, int lIndex,
                          GlobalIntegral& glInt,
                          const TimeDomain& time)
{
  if (m_basis.empty()) return true; // silently ignore empty patches
  if (!myElms.empty() && myElms.front() == -1) return true;

  PROFILE2("ASMu3Dmx::integrate(B)");

  const LR::LRSplineVolume* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != lrspline.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  const bool piolaMapping = piolaType != 0;

  // Get Gaussian quadrature points and weights
  int nGP = integrand.getBouIntegrationPoints(nGauss);
  const double* xg = GaussQuadrature::getCoord(nGP);
  const double* wg = GaussQuadrature::getWeight(nGP);
  if (!xg || !wg) return false;

  // Find the parametric direction of the face normal {-3,-2,-1, 1, 2, 3}
  const int faceDir = (lIndex+1)/((lIndex%2) ? -2 : 2);

  const int t1 = 1 + abs(faceDir)%3; // first tangent direction
  const int t2 = 1 + t1%3;           // second tangent direction

  std::map<char,size_t>::const_iterator iit = firstBp.find(lIndex);
  size_t firstp = iit == firstBp.end() ? 0 : iit->second;

  // Lambda function mapping face index to LR enum value
  auto&& getFaceEnum = [](int faceIndex) -> LR::parameterEdge
  {
    switch (faceIndex) {
    case 1: return LR::WEST;
    case 2: return LR::EAST;
    case 3: return LR::SOUTH;
    case 4: return LR::NORTH;
    case 5: return LR::BOTTOM;
    case 6: return LR::TOP;
    }
    return LR::NONE;
  };

  // Fetch all elements on the chosen face
  std::vector<LR::Element*> edgeElms;
  this->getBasis(itgBasis)->getEdgeElements(edgeElms,getFaceEnum(lIndex));


  // === Assembly loop over all elements on the patch face =====================

  for (LR::Element* el : edgeElms)
  {
    int iEl = el->getId();
    if (!this->isElementInPartition(iEl)) {
      firstp += nGP*nGP;
      continue;
    }

    std::vector<int>    els;
    std::vector<size_t> elem_sizes;
    this->getElementsAt(el->midpoint(),els,&elem_sizes);

    MxFiniteElement fe(elem_sizes);
    fe.iel = MLGE[iEl];

    // Compute parameter values of the Gauss points over the whole element
    std::array<Vector,3> gpar;
    for (int d = 0; d < 3; d++)
      if (-1-d == faceDir)
      {
        gpar[d].resize(1);
        gpar[d].fill(this->getBasis(itgBasis)->startparam(d));
      }
      else if (1+d == faceDir)
      {
        gpar[d].resize(1);
        gpar[d].fill(this->getBasis(itgBasis)->endparam(d));
      }
      else
        this->getGaussPointParameters(gpar[d],d,nGP,iEl+1,xg);

    fe.xi = fe.eta = fe.zeta = faceDir < 0 ? -1.0 : 1.0;
    fe.u = gpar[0](1);
    fe.v = gpar[1](1);
    fe.w = gpar[2](1);

    BasisValues bfs(m_basis.size() + separateGeometry);
    Matrix Xnod, Jac;

    double param[3] = { fe.u, fe.v, fe.w };
    Vec4   X(param,time.t);
    Vec3   normal;
    double dXidu[3];

    // Get element face area in the parameter space
    double dA = 0.25*this->getParametricArea(iEl+1,abs(faceDir));
    if (dA < 0.0) return false; // topology error (probably logic error)

    // Set up control point coordinates for current element
    if (!this->getElementCoordinates(Xnod,iEl+1))
      return false;

    if (integrand.getIntegrandType() & Integrand::ELEMENT_CORNERS)
      fe.h = this->getElementCorners(iEl+1,fe.XC);

    if (integrand.getIntegrandType() & Integrand::G_MATRIX)
      // Element size in parametric space
      for (int i = 0; i < 3; i++)
        dXidu[i] = el->getParmax(i) - el->getParmin(i);

    // Initialize element quantities
    LocalIntegral* A = integrand.getLocalIntegral(elem_sizes,fe.iel,true);
    bool ok = integrand.initElementBou(MNPC[iEl],elem_sizes,nb,*A);


    // --- Integration loop over all Gauss points in each direction ------------

    fe.iGP = firstp; // Global integration point counter
    firstp += nGP*nGP;

    for (int j = 0; j < nGP; j++)
      for (int i = 0; i < nGP; i++, fe.iGP++)
      {
        // Local element coordinates and parameter values
        // of current integration point
        int k1, k2, k3;
        switch (abs(faceDir))
        {
          case 1: k2 = i; k3 = j; k1 = 0; break;
          case 2: k1 = i; k3 = j; k2 = 0; break;
          case 3: k1 = i; k2 = j; k3 = 0; break;
          default: k1 = k2 = k3 = 0;
        }
        if (gpar[0].size() > 1)
        {
          fe.xi = xg[k1];
          fe.u = param[0] = gpar[0](k1+1);
        }
        if (gpar[1].size() > 1)
        {
          fe.eta = xg[k2];
          fe.v = param[1] = gpar[1](k2+1);
        }
        if (gpar[2].size() > 1)
        {
          fe.zeta = xg[k3];
          fe.w = param[2] = gpar[2](k3+1);
        }

        if (separateGeometry && piolaMapping) {
          // The Piola mapping needs the second derivatives of the geometry
          Go::BasisDerivs2 splineg;
          geo->computeBasis(fe.u, fe.v, fe.w, splineg, els.back()-1);
          SplineUtils::extractBasis(splineg,bfs.back().N,
                                    bfs.back().dNdu,bfs.back().d2Ndu2);
        }
        else if (separateGeometry)
          this->evaluateBasis(els.back()-1, fe.u, fe.v, fe.w,
                              bfs.back().N, bfs.back().dNdu, ASM::GEOMETRY_BASIS);

        // Fetch basis function derivatives at current integration point
        for (size_t b = 1; b <= m_basis.size(); ++b)
          this->evaluateBasis(els[b-1]-1, fe, bfs[b-1].dNdu, b);

        // Compute basis function derivatives and the face normal
        const double detJ = fe.Jacobian(Jac,normal,Xnod,itgBasis,bfs,t1,t2);
        if (detJ < 0.0)
          ok = false;
        else if (piolaMapping) {
          // The mapping is scaled by |J|, not by the face dilation
          const double dS_ip = fe.detJxW;
          fe.detJxW = detJ;
          fe.piolaMapping(Jac,Xnod,bfs,
                          piolaType & Integrand::CONTRAVARIANT,
                          piolaType & Integrand::COVARIANT);
          fe.detJxW = dS_ip;
        }

        if (faceDir < 0) normal *= -1.0;

        // Compute G-matrix
        if (integrand.getIntegrandType() & Integrand::G_MATRIX)
          utl::getGmat(Jac,dXidu,fe.G);

        // Cartesian coordinates of current integration point
        X.assign(Xnod * (separateGeometry ? bfs.back().N : fe.basis(itgBasis)));

        // Evaluate the integrand and accumulate element contributions
        fe.detJxW *= dA*wg[i]*wg[j];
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


bool ASMu3Dmx::evalSolution (Matrix& sField, const Vector& locSol,
                             const RealArray* gpar, bool,
                             int deriv, int nf) const
{
  size_t nPoints = gpar[0].size();
  if (nPoints != gpar[1].size() || nPoints != gpar[2].size())
    return false;

  Go::BasisPts spline;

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
    this->getElementsAt({gpar[0][i],gpar[1][i],gpar[2][i]},els);
    RealArray Ztmp;
    const double* locPtr = locSol.ptr();
    for (size_t j = 0; j < m_basis.size(); ++j) {
      if (nc[j] == 0)
        continue;

      const LR::Element* el = m_basis[j]->getElement(els[j]-1);

      // Evaluate basis function values/derivatives at current parametric point
      // and multiply with control point values to get the point-wise solution
      m_basis[j]->computeBasis(gpar[0][i],gpar[1][i],gpar[2][i],spline,els[j]-1);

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


bool ASMu3Dmx::evalSolutionPiola (Matrix& sField, const Vector& locSol,
                                  const RealArray* gpar, bool,
                                  bool includeUnmapped) const
{
  size_t nPoints = gpar[0].size();
  if (nPoints != gpar[1].size() || nPoints != gpar[2].size())
    return false;

  if (std::any_of(nfx.begin(), nfx.begin() + 3,
                  [](const unsigned char in) { return in > 1; })) {
    std::cerr << "*** ASMu3Dmx::evalSolution: Piola mapping requires "
              << "a single field on each Piola mapped basis" << std::endl;
    return false;
  }

  // A compatible space may have more bases than fields, the last basis
  // without any, such as for a curl-compatible field alone
  const size_t nbf = std::min(nb.size(), nfx.size());
  const size_t lenAll = std::inner_product(nb.begin(), nb.begin() + nbf,
                                           nfx.begin(), 0u);
  const size_t lenVel = nb[0] + nb[1] + nb[2];
  const size_t len = includeUnmapped ? lenAll : lenVel;
  const size_t nFields = includeUnmapped
                       ? std::accumulate(nfx.begin(), nfx.end(), 0) : 3;

  if (locSol.size() != len && !(!includeUnmapped && locSol.size() == lenAll)) {
    std::cerr << "*** ASMu3Dmx::evalSolutionPiola: Unexpected solution size ("
              << locSol.size() << "), expected " << len;
    if (!includeUnmapped && lenAll != len)
      std::cerr << " or " << lenAll;
    std::cerr << std::endl;
    return false;
  }
  const size_t nBasis = includeUnmapped ? nfx.size() : 3;

  const LR::LRSplineVolume* geo = this->getBasis(ASM::GEOMETRY_BASIS);

  Go::BasisPts spline;

  // Evaluate the primary solution field at each point
  sField.resize(nFields, nPoints);
  for (size_t i = 0; i < nPoints; i++)
  {
    std::vector<int>    els;
    std::vector<size_t> elem_size;
    this->getElementsAt({gpar[0][i],gpar[1][i],gpar[2][i]},els,&elem_size);
    const double* locPtr = locSol.ptr();
    Vectors coefs(nfx.size());
    MxFiniteElement fe(elem_size);
    for (size_t j = 0; j < nBasis; ++j)
    {
      const LR::Element* el = m_basis[j]->getElement(els[j]-1);

      // Evaluate basis function values at current parametric point
      m_basis[j]->computeBasis(gpar[0][i],gpar[1][i],gpar[2][i],spline,els[j]-1);
      coefs[j].resize(spline.basisValues.size() * nfx[j]);
      size_t r = 1;
      for (const LR::Basisfunction* b : el->support())
        for (size_t n = 0; n < nfx[j]; ++n)
          coefs[j](r++) = *(locPtr + b->getId()*nfx[j] + n);
      fe.basis(j+1) = spline.basisValues;
      locPtr += nfx[j] * nb[j];
    }
    Go::BasisDerivs splineg;
    geo->computeBasis(gpar[0][i],gpar[1][i],gpar[2][i],splineg,els.back()-1);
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
    Vector c(coefs[0]);
    c.push_back(coefs[1].begin(), coefs[1].end());
    c.push_back(coefs[2].begin(), coefs[2].end());
    Vector Ytmp;
    P->multiply(c, Ytmp);
    if (includeUnmapped)
      for (size_t b = 3; b < nfx.size(); ++b)
        for (size_t n = 0; n < nfx[b]; ++n)
          Ytmp.push_back(coefs[b].dot(fe.basis(b+1), n, nfx[b]));
    sField.fillColumn(1+i,Ytmp);
  }

  return true;
}


bool ASMu3Dmx::evalSolution (Matrix& sField, const IntegrandBase& integrand,
                             const RealArray* gpar, bool) const
{
#ifdef SP_DEBUG
  std::cout <<"ASMu3Dmx::evalSolution(Matrix&,const IntegrandBase&,const RealArray*,bool)\n";
#endif

  sField.resize(0,0);

  // TODO: investigate the possibility of doing "regular" refinement by
  //       uniform tesselation grid and ignoring LR mesh lines

  size_t nPoints = gpar[0].size();
  bool use2ndDer = integrand.getIntegrandType() & Integrand::SECOND_DERIVATIVES;
  if (nPoints != gpar[1].size() || nPoints != gpar[2].size())
    return false;

  const LR::LRSplineVolume* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  const bool separateGeometry = geo != lrspline.get();
  const int piolaType = integrand.getIntegrandType() & Integrand::PIOLA_MAPPING;
  const bool piolaMapping = separateGeometry && piolaType != 0;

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
    this->getElementsAt({gpar[0][i],gpar[1][i],gpar[2][i]},els,&elem_sizes);

    // Evaluate the basis functions at current parametric point
    MxFiniteElement fe(elem_sizes,firstIp+i);
    BasisValues     bfs(m_basis.size() + separateGeometry);

    if (use2ndDer || piolaMapping)
      for (size_t b = 0; b < bfs.size(); ++b) {
        Go::BasisDerivs2 spline;
        const LR::LRSplineVolume* sv = b < m_basis.size() ? m_basis[b].get() : geo;
        sv->computeBasis(gpar[0][i],gpar[1][i],gpar[2][i],spline,els[b]-1);
        SplineUtils::extractBasis(spline,
                                  b < m_basis.size() ? fe.basis(b+1) : bfs.back().N,
                                  bfs[b].dNdu,bfs[b].d2Ndu2);
      }
    else
      for (size_t b = 0; b < bfs.size(); ++b) {
        Go::BasisDerivs spline;
        const LR::LRSplineVolume* sv = b < m_basis.size() ? m_basis[b].get() : geo;
        sv->computeBasis(gpar[0][i],gpar[1][i],gpar[2][i],spline,els[b]-1);
        SplineUtils::extractBasis(spline,
                                  b < m_basis.size() ? fe.basis(b+1) : bfs.back().N,
                                  bfs[b].dNdu);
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
    fe.w = param[2] = gpar[2][i];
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


bool ASMu3Dmx::refine (const LR::RefineData& prm, Vectors& sol)
{
  if (shareFE)
    return true;

  if (prm.errors.empty() && prm.elements.empty())
    return true;

  for (Vector& solvec : sol)
    for (size_t j = 0; j < m_basis.size(); j++) {
      Vector bVec;
      this->extractNodeVec(solvec, bVec, 0, j+1);
      LR::extendControlPoints(m_basis[j].get(), bVec, nfx[j]);
    }

  if (doRefine(prm, this->getBasis(ASM::REFINEMENT_BASIS))) {
    size_t mult2b = m_basis.size();
    if (ASMmxBase::Type == REDUCED_CONT_RAISE_BASIS1)
      mult2b = 0;
    else if (ASMmxBase::Type == REDUCED_CONT_RAISE_BASIS2)
      mult2b = 1;
    for (size_t j = 0; j < m_basis.size(); ++j)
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
        if (!LR::contractControlPoints(m_basis[j].get(), sol[i], nfx[j], ofs))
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


Vec3 ASMu3Dmx::getCoord (size_t inod) const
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


void ASMu3Dmx::generateThreadGroups (const Integrand& integrand, bool silence,
                                     bool ignoreGlobalLM)
{
  int p1 = 0;
  if (ASMmxBase::compatibleSpace())
    threadBasis = this->getBasis(4);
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
    secConstraint = {this->getBasis(1),this->getBasis(2),this->getBasis(3)};
    if (ASMmxBase::includeExtra)
      secConstraint.push_back(this->getBasis(5));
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


void ASMu3Dmx::remapErrors (RealArray& errors,
                            const RealArray& origErr, bool elemErrors) const
{
  const LR::LRSplineVolume* geo = this->getBasis(ASMmxBase::itgBasis);
  for (const LR::Element* elm : geo->getAllElements()) {
    int rEl = refB->getElementContaining(elm->midpoint());
    if (elemErrors)
      errors[rEl] += origErr[elm->getId()];
    else
      for (LR::Basisfunction* b : refB->getElement(rEl)->support())
        errors[b->getId()] += origErr[elm->getId()];
  }
}


size_t ASMu3Dmx::getNoRefineNodes() const
{
  return refB->nBasisFunctions();
}


size_t ASMu3Dmx::getNoRefineElms() const
{
  return refB->nElements();
}


void ASMu3Dmx::getElementsAt (const RealArray& param,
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
  const LR::LRSplineVolume* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  if (geo != lrspline.get())
    elms.push_back(1+geo->getElementContaining(param));
}


bool ASMu3Dmx::connectPatch (int face, ASM3D& neighbor, int nface, int norient,
                             int basis, bool coordCheck, int thick)
{
  ASMu3Dmx* neighMx = dynamic_cast<ASMu3Dmx*>(&neighbor);
  if (!neighMx) return false;

  for (size_t i = 1; i <= m_basis.size(); i++)
    if (basis == 0 ? this->isContinuousBasis(i)
                   : i == static_cast<size_t>(basis))
      if (!this->connectBasis(face,*neighMx,nface,norient,i,0,0,
                              coordCheck,thick))
        return false;

  this->addNeighbor(neighMx);
  return true;
}


void ASMu3Dmx::getBoundaryNodes (int lIndex, IntVec& nodes, int basis,
                                 int thick, int orient, bool local) const
{
  if (basis > 0)
    this->ASMu3D::getBoundaryNodes(lIndex,nodes,basis,thick,orient,local);
  else
    for (size_t b = 1; b <= this->getNoBasis(); b++)
      this->ASMu3D::getBoundaryNodes(lIndex,nodes,b,thick,orient,local);
}


bool ASMu3Dmx::separateProjectionBasis () const
{
  return std::none_of(m_basis.begin(), m_basis.end(),
                      [this](const SplinePtr& entry)
                      { return entry == projB; });
}



bool ASMu3Dmx::evaluate (const FunctionBase* func, RealArray& vec,
                       int basisNum, double time) const
{
  if (basisNum < 1 || basisNum > static_cast<int>(m_basis.size()))
  {
    std::cerr <<" *** ASMu3Dmx::evaluate: Invalid basis "<< basisNum
              <<", the patch has "<< m_basis.size() <<"."<< std::endl;
    return false;
  }

  // An integrand for the thread groups of the projection, which uses none
  class Projection : public IntegrandBase
  {
  public:
    explicit Projection(unsigned short int n) : IntegrandBase(n) {}
  };

  std::stringstream str;
  str << *m_basis[basisNum-1];
  ASMu3D pch(func->dim());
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
