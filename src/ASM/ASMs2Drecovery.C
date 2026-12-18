// $Id$
//==============================================================================
//!
//! \file ASMs2Drecovery.C
//!
//! \date Feb 20 2012
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Recovery of secondary solutions for structured 2D spline FE models.
//!
//==============================================================================

#include "Function.h"
#include "GoTools/geometry/SplineSurface.h"
#include "GoTools/geometry/SurfaceInterpolator.h"

#include "ASMs2Dmx.h"
#include "ItgPoint.h"
#include "Field.h"
#include "IntegrandBase.h"
#include "CoordinateMapping.h"
#include "GaussQuadrature.h"
#include "GlbL2projector.h"
#include "SparseMatrix.h"
#include "DenseMatrix.h"
#include "SplineUtils.h"
#include "Profiler.h"
#include "Vec3.h"
#include <GoTools/geometry/SplineCurve.h>
#include <array>


bool ASMs2D::getGrevilleParameters (RealArray& prm, int dir, int basisNum) const
{
  if (dir < 0 || dir > 1) return false;

  const Go::BsplineBasis& basis = this->getBasis(basisNum)->basis(dir);

  prm.resize(basis.numCoefs());
  for (size_t i = 0; i < prm.size(); i++)
    prm[i] = basis.grevilleParameter(i);

  return true;
}


bool ASMs2D::getQuasiInterplParameters (RealArray& prm, int dir) const
{
  if (!surf || dir < 0 || dir > 1) return false;

  const Go::BsplineBasis& basis = surf->basis(dir);

  RealArray knots_simple;
  basis.knotsSimple(knots_simple);

  prm.clear();
  for (size_t i = 0; i+1 < knots_simple.size(); i++)
  {
    prm.push_back(knots_simple[i]);
    prm.push_back(0.5*(knots_simple[i]+knots_simple[i+1]));
  }
  prm.push_back(knots_simple.back());

  return true;
}


bool ASMs2D::evaluate (const ASMbase* basis, const Vector& locVec,
		       RealArray& vec, int basisNum) const
{
  const ASMs2D* pch = dynamic_cast<const ASMs2D*>(basis);
  if (!pch) return false;

  // Compute parameter values of the result sampling points (Greville points)
  std::array<RealArray,2> gpar;
  for (int dir = 0; dir < 2; dir++)
    if (!this->getGrevilleParameters(gpar[dir],dir,basisNum))
      return false;

  // Evaluate the result field at all sampling points.
  // Note: it is here assumed that *basis and *this have spline bases
  // defined over the same parameter domain.
  Matrix sValues;
  if (!pch->evalSolution(sValues,locVec,gpar.data()))
    return false;

  const Go::SplineSurface* surf = this->getBasis(basisNum);

  // Project the results onto the spline basis to find control point
  // values based on the result values evaluated at the Greville points.
  // Note that we here implicitly assume that the number of Greville points
  // equals the number of control points such that we don't have to resize
  // the result array. Think that is always the case, but beware if trying
  // other projection schemes later.

  RealArray weights;
  if (surf->rational())
    surf->getWeights(weights);

  Go::SplineSurface* surf_new =
    Go::SurfaceInterpolator::regularInterpolation(surf->basis(0),
						  surf->basis(1),
						  gpar[0], gpar[1],
						  sValues, sValues.rows(),
						  surf->rational(), weights);

  vec.assign(surf_new->coefs_begin(),surf_new->coefs_end());
  delete surf_new;

  return true;
}


Go::SplineSurface* ASMs2D::projectSolution (const IntegrandBase& integrnd) const
{
  PROFILE2("ASMs2D::projectSolution");

  const int basis = 1;

  // Compute parameter values of the result sampling points (Greville points)
  std::array<RealArray,2> gpar;
  for (int dir = 0; dir < 2; dir++)
    if (!this->getGrevilleParameters(gpar[dir],dir,basis))
      return nullptr;

  // Evaluate the secondary solution at all sampling points
  Matrix sValues;
  if (!this->evalSolution(sValues,integrnd,gpar.data()) || sValues.rows() == 0)
    return nullptr;

  const Go::SplineSurface* psurf = this->getBasis(basis);

  // Project the results onto the spline basis to find control point
  // values based on the result values evaluated at the Greville points.
  // Note that we here implicitly assume that the number of Greville points
  // equals the number of control points such that we don't have to resize
  // the result array. Think that is always the case, but beware if trying
  // other projection schemes later.

  RealArray weights;
  if (psurf->rational())
    psurf->getWeights(weights);

  return Go::SurfaceInterpolator::regularInterpolation(psurf->basis(0),
                                                       psurf->basis(1),
                                                       gpar[0], gpar[1],
                                                       sValues, sValues.rows(),
                                                       psurf->rational(),
                                                       weights);
}


Go::GeomObject* ASMs2D::evalSolution (const IntegrandBase& integrand) const
{
  return this->projectSolution(integrand);
}


bool ASMs2D::assembleL2matrices (SystemMatrix& A, SystemVector& B,
                                 const L2Integrand& integrand,
                                 bool continuous) const
{
  const Go::SplineSurface* geo  = this->getBasis(ASM::GEOMETRY_BASIS);
  const Go::SplineSurface* proj = this->getBasis(ASM::PROJECTION_BASIS);
  const bool separateProjBasis = proj != geo;
  const bool singleBasis = !separateProjBasis && this->getNoBasis() == 1;
  const bool checkAge = this->getElementActivator() != nullptr;
  if (separateProjBasis && checkAge)
  {
    std::cerr <<" *** ASMs2D::assembleL2matrices: Separate projection basis "
              <<" can not be used with element activation."<< std::endl;
    return false;
  }

  const int p1 = proj->order_u();
  const int p2 = proj->order_v();
  const int n1 = proj->numCoefs_u();
  const int nel1 = n1 - p1 + 1;
  const int pmax = p1 > p2 ? p1 : p2;

  // Get Gaussian quadrature point coordinates (and weights if continuous)
  const int ng1 = continuous ? this->getNoGaussPt(pmax,true) : p1 - 1;
  const int ng2 = continuous ? ng1 : p2 - 1;
  const double* xg = GaussQuadrature::getCoord(ng1);
  const double* yg = GaussQuadrature::getCoord(ng2);
  const double* wg = continuous ? GaussQuadrature::getWeight(ng1) : nullptr;
  if (!xg || !yg) return false;
  if (continuous && !wg) return false;

  // Compute parameter values of the Gauss points over the whole patch
  std::array<RealArray,2> gpar;
  SplineUtils::getGaussParameters(gpar[0],ng1,xg,proj->basis_u());
  SplineUtils::getGaussParameters(gpar[1],ng2,yg,proj->basis_v());

  // Evaluate basis functions at all integration points
  std::vector<Go::BasisPtsSf>    spl1;
  std::vector<Go::BasisDerivsSf> spl2;
  if (continuous)
    geo->computeBasisGrid(gpar[0],gpar[1],spl2);

  if (!continuous || separateProjBasis)
    proj->computeBasisGrid(gpar[0],gpar[1],spl1);

  // Evaluate the secondary solution at all integration points
  Matrix sField;
  if (!integrand.evaluate(sField,gpar.data()))
  {
    std::cerr <<" *** ASMs2D::assembleL2matrices: Failed for patch "<< idx+1
              <<" nPoints="<< gpar[0].size()*gpar[1].size() << std::endl;
    return false;
  }

  const size_t npnod = this->getNoProjectionNodes();
  const IntMat gmnpc = this->getElmNodes(ASM::PROJECTION_BASIS);
  A.preAssemble(gmnpc, gmnpc.size());


  // === Assembly loop over all elements in the patch ==========================

  bool ok = true;
  for (size_t g = 0; g < projThreadGroups.size() && ok; g++)
#pragma omp parallel for schedule(static)
    for (size_t t = 0; t < projThreadGroups[g].size(); t++)
    {
      double dA = 1.0;
      Vector phi(p1*p2);
      Matrix dNdu, Xnod, J;
      for (int iel : projThreadGroups[g][t])
      {
        if (checkAge && this->inActiveElement(iel,integrand.getTimeLevel()))
          continue; // inactive element

        const IntVec& mnpc = gmnpc[iel];
        if (mnpc.empty())
          continue;

        int i1 = iel % nel1;
        int i2 = iel / nel1;
        int ip = (i2*ng1*nel1 + i1)*ng2;

        if (continuous)
        {
          // Set up control point (nodal) coordinates for current element
          bool skip = false;
          if (singleBasis)
          {
            if (!this->getElementCoordinates(Xnod,1+iel))
              skip = true;
            if ((dA = 0.25*this->getParametricArea(1+iel)) < 0.0)
              skip = true;
          }
          else
          {
            if (!this->getElementCoordinatesPrm(Xnod,
                                                gpar[0][i1*ng1],
                                                gpar[1][i2*ng2]))
              skip = true;
            if ((dA = 0.25 * proj->knotSpan(0,mnpc.back() % n1)
                           * proj->knotSpan(1,mnpc.back() / n1)) < 0.0)
              skip = true; // topology error (probably logic error)
          }
          if (skip)
          {
            ok = false;
            continue;
          }
        }

        // --- Integration loop over all Gauss points in each direction --------

        Matrix eA(p1*p2, p1*p2);
        Vectors eB(sField.rows(), Vector(p1*p2));
        for (int j = 0; j < ng2; j++, ip += ng1*(nel1-1))
          for (int i = 0; i < ng1; i++, ip++)
          {
            if (continuous)
              SplineUtils::extractBasis(spl2[ip],phi,dNdu);

            if (!continuous || separateProjBasis)
              phi = spl1[ip].basisValues;

            // Compute the Jacobian inverse and derivatives
            double dJw = 1.0;
            if (continuous)
            {
              dJw = dA*wg[i]*wg[j]*utl::Jacobian(J,dNdu,Xnod,dNdu,false);
              if (dJw == 0.0) continue; // skip singular points
            }

            // Integrate the mass matrix
            eA.outer_product(phi, phi, true, dJw);

            // Integrate the rhs vector B
            for (size_t r = 1; r <= sField.rows(); r++)
              eB[r-1].add(phi,sField(r,ip+1)*dJw);
          }

        A.assemble(eA, mnpc);
        B.assemble(eB, mnpc, npnod);
      }
    }

  return ok;
}


Go::SplineSurface* ASMs2D::scRecovery (const IntegrandBase& integrand) const
{
  PROFILE2("ASMs2D::scRecovery");

  const int m = integrand.derivativeOrder();
  const int p1 = surf->order_u();
  const int p2 = surf->order_v();
  const int nel1 = surf->numCoefs_u() - p1 + 1;

  // Get Gaussian quadrature point coordinates
  const int ng1 = p1 - m;
  const int ng2 = p2 - m;
  const double* xg = GaussQuadrature::getCoord(ng1);
  const double* yg = GaussQuadrature::getCoord(ng2);
  if (!xg || !yg) return nullptr;

  // Compute parameter values of the Gauss points over the whole patch
  std::array<RealArray,2> gpar;
  SplineUtils::getGaussParameters(gpar[0],ng1,xg,surf->basis_u());
  SplineUtils::getGaussParameters(gpar[1],ng2,yg,surf->basis_v());

#if SP_DEBUG > 2
  for (size_t j = 0; j < gpar[1].size(); j++)
    for (size_t i = 0; i < gpar[0].size(); i++)
      std::cout <<"Gauss point "<< i <<","<< j <<" = "
		<< gpar[0][i] <<" "<< gpar[1][j] << std::endl;
#endif

  // Evaluate the secondary solution at all Gauss points
  Matrix sField;
  if (!this->evalSolution(sField,integrand,gpar.data()))
    return nullptr;

  // Compute parameter values of the Greville points
  if (!this->getGrevilleParameters(gpar[0],0)) return nullptr;
  if (!this->getGrevilleParameters(gpar[1],1)) return nullptr;

  const int n1 = p1 - m + 1; // Patch size in first parameter direction
  const int n2 = p2 - m + 1; // Patch size in second parameter direction

  const size_t nCmp = sField.rows(); // Number of result components
  const size_t nPol = (n1+1)*(n2+1); // Number of terms in polynomial expansion

  // Lambda functions evaluating the monomials in 2D up to the specified order.
  auto evalMonomials = [n1,n2,nPol](double x, double y, Vector& P)
  {
    P.resize(nPol);
    P.fill(1.0);

    int i, j, k, ip = 1;
    for (j = 0; j <= n2; j++)
      for (i = 0; i <= n1; i++, ip++)
      {
        for (k = 0; k < i; k++) P(ip) *= x;
        for (k = 0; k < j; k++) P(ip) *= y;
      }
  };

  Matrix sValues(nCmp,gpar[0].size()*gpar[1].size());
  Vector P(nPol);
  Go::Point X, G;

  // Loop over all Greville points
  int istart, jstart = 0;
  size_t ig, jg, k, l, ip = 1;
  for (jg = 0; jg < gpar[1].size(); jg++)
    for (ig = 0; ig < gpar[0].size(); ig++, ip++)
    {
      // Special case for the first and last Greville points in each direction
      if (ig == 0)
	istart = 1;
      else if (ig < gpar[0].size()-1)
	istart = ig;
      if (jg == 0)
	jstart = 1;
      else if (jg < gpar[1].size()-1)
	jstart = jg;

      // Physical coordinates of current Greville point
      surf->point(G,gpar[0][ig],gpar[1][jg]);

#if SP_DEBUG > 1
      std::cout <<"\nGreville point "<< ig <<","<< jg <<" (u,v) = "
		<< gpar[0][ig] <<" "<< gpar[1][jg] <<" X = "<< G << std::endl;
#endif

      // Set up the local projection matrices
      DenseMatrix A(nPol,nPol,true);
      Matrix B(nPol,nCmp);

      // Loop over all non-zero knot-spans in the support of
      // the basis function associated with current Greville point
      for (int js = jstart; js < jstart+n2; js++)
	if (js >= p2-1 && surf->knotSpan(1,js) > 0.0)
	  for (int is = istart; is < istart+n1; is++)
	    if (is >= p1-1 && surf->knotSpan(0,is) > 0.0)
	    {
	      // Loop over the Gauss points in current knot-span
	      int jp = ((js-p2+1)*ng1*nel1 + is-p1+1)*ng2 + 1;
	      for (int j = 0; j < ng2; j++, jp += ng1*(nel1-1))
		for (int i = 0; i < ng1; i++, jp++)
		{
		  // Fetch parameter values of current integration point
		  double u = gpar[0][i+ng1*(is-p1+1)];
		  double v = gpar[1][j+ng2*(js-p2+1)];

		  // Evaluate the polynomial expansion at current Gauss point
		  surf->point(X,u,v);
		  evalMonomials(X[0]-G[0],X[1]-G[1],P);

#if SP_DEBUG > 1
		  std::cout <<"Itg. point "<< i <<","<< j <<" (u,v) = "
			    << u <<" "<< v <<" X = "<< X <<" P-matrix:"<< P;
#endif

		  for (k = 1; k <= nPol; k++)
		  {
		    // Accumulate the projection matrix, A += P^t * P
		    for (l = k; l <= nPol; l++) // do the upper triangle only
		      A(k,l) += P(k)*P(l);

		    // Accumulate the right-hand-side matrix, B += P^t * sigma
		    for (l = 1; l <= nCmp; l++)
		      B(k,l) += P(k)*sField(l,jp);
		  }
		}
	    }

#if SP_DEBUG > 2
      std::cout <<"---- Matrix A -----"<< A
                <<"-------------------"<< std::endl;
      std::cout <<"---- Vector B -----"<< B
                <<"-------------------"<< std::endl;
#endif

      // Solve the local equation system
      if (!A.solve(B)) return nullptr;

      // Evaluate the projected field at current Greville point (first row of B)
      for (l = 1; l <= nCmp; l++)
	sValues(l,ip) = B(1,l);

#if SP_DEBUG > 1
      std::cout <<"Greville point "<< ig <<","<< jg <<" :";
      for (k = 1; k <= nCmp; k++)
	std::cout <<" "<< sValues(k,ip);
      std::cout << std::endl;
#endif
    }

  // Project the Greville point results onto the spline basis
  // to find the control point values

  RealArray weights;
  if (surf->rational())
    surf->getWeights(weights);

  return Go::SurfaceInterpolator::regularInterpolation(surf->basis(0),
						       surf->basis(1),
						       gpar[0], gpar[1],
						       sValues, nCmp,
						       surf->rational(),
						       weights);
}


#include "ASMs2DInterpolate.C" // TODO: inline these methods instead...


/*!
  \note A Variation Diminishing Spline Approximation is used here as the
  regular interpolation method in GoTools only works with uniform knots.
*/

bool ASMs2D::evaluate (const Field* field, RealArray& vec, int basisNum) const
{
  // Compute parameter values of the result sampling points (Greville points)
  std::array<RealArray,2> gpar;
  for (int dir = 0; dir < 2; dir++)
    if (!this->getGrevilleParameters(gpar[dir],dir,basisNum))
      return false;

  // Evaluate the result field at all sampling points.
  // Note: it is here assumed that *basis and *this have spline bases
  // defined over the same parameter domain.
  Vector sValues;
  sValues.reserve(gpar[0].size()*gpar[1].size());
  for (double v : gpar[1])
    for (double u : gpar[0])
      sValues.push_back(field->valueFE(ItgPoint(u,v)));

  // Project the results onto the spline basis to find control point
  // values based on the result values evaluated at the Greville points.
  // Note that we here implicitly assume that the number of Greville points
  // equals the number of control points such that we don't have to resize
  // the result array. Think that is always the case, but beware if trying
  // other projection schemes later.

  Go::SplineSurface* surf_new =
    VariationDiminishingSplineApproximation(this->getBasis(basisNum),sValues,1);

  vec.assign(surf_new->coefs_begin(),surf_new->coefs_end());
  delete surf_new;

  return true;
}


// L2-Projection: Least-square approximation; global approximation
Go::SplineSurface* ASMs2D::projectSolutionLeastSquare (const IntegrandBase& integrand) const
{
  if (!surf) return nullptr;

  // Get Gaussian quadrature points and weights
  const int p1 = surf->order_u();
  const int p2 = surf->order_v();
  const int ng = this->getNoGaussPt(p1 > p2 ? p1 : p2, true);

  const double* xg = GaussQuadrature::getCoord(ng);
  const double* wg = GaussQuadrature::getWeight(ng);
  if (!xg || !wg) return nullptr;

  // Compute parameter values of the result sampling points (Gauss points)
  std::array<RealArray,2> gpar, wgpar;
  for (int dir = 0; dir < 2; dir++)
  {
    // Get Gauss parameter values and associated weights
    const Go::BsplineBasis& basis = surf->basis(dir);
    SplineUtils::getGaussParameters(gpar[dir],ng,xg,basis);
    RealArray::const_iterator knotit = basis.begin();
    RealArray& tmp = wgpar[dir];
    tmp.reserve(ng*(basis.numCoefs()-basis.order()));
    for (int i = basis.order(); i <= basis.numCoefs(); i++)
    {
      double d = knotit[i] - knotit[i-1];
      for (int j = 0; j < ng; j++)
        tmp.push_back(d > 0.0 ? wg[j]*d*0.5 : 0.0);
    }
  }

  // Evaluate the secondary solution at all sampling points (Gauss points)
  Matrix sValues;
  if (!this->evalSolution(sValues,integrand,gpar.data()))
    return nullptr;

  RealArray weights;
  if (surf->rational())
    surf->getWeights(weights);

  return leastsquare_approximation(surf->basis(0),
				   surf->basis(1),
				   gpar[0], gpar[1],
				   wgpar[0], wgpar[1],
				   sValues,
				   sValues.rows(),
				   surf->rational(),
				   weights);
}


// Quasi-Interpolation; local interpolation method
Go::SplineSurface* ASMs2D::projectSolutionLocal (const IntegrandBase& integrand) const
{
  // Compute parameter values of the result sampling points
  // (the Quasi-Interpolation points)
  std::array<RealArray,2> gpar;
  for (int dir = 0; dir < 2; dir++)
    if (!this->getQuasiInterplParameters(gpar[dir],dir))
      return nullptr;

  // Evaluate the secondary solution at all sampling points
  Matrix sValues;
  if (!this->evalSolution(sValues,integrand,gpar.data()))
    return nullptr;

  RealArray weights;
  if (surf->rational())
    surf->getWeights(weights);

  return quasiInterpolation(surf->basis(0),
			    surf->basis(1),
			    gpar[0], gpar[1],
			    sValues,
			    sValues.rows(),
			    surf->rational(),
			    weights);
}


// Variation Diminishing Spline Approximation (VDSA); local approx. method
Go::SplineSurface* ASMs2D::projectSolutionLocalApprox (const IntegrandBase& integrand) const
{
  // Compute parameter values of the result sampling points (Greville points)
  std::array<RealArray,2> gpar;
  for (int dir = 0; dir < 2; dir++)
    if (!this->getGrevilleParameters(gpar[dir],dir))
      return nullptr;

  // Evaluate the secondary solution at all sampling points
  Matrix sValues;
  if (!this->evalSolution(sValues,integrand,gpar.data()))
    return nullptr;

  // Project onto the geometry basis
  return VariationDiminishingSplineApproximation(surf.get(),sValues,sValues.rows());
}


/*!
  This method projects the function describing the in-homogeneous Dirichlet
  boundary condition onto the spline basis defining the boundary curve,
  in order to find the control point values which are used as the prescribed
  values of the boundary DOFs.
  On a Piola mapped basis the prescribed value lives in the physical frame
  whereas the constrained degree of freedom is a coefficient of the reference
  basis, so the value has to be pulled back before it is fitted along the
  boundary. A prescribed velocity vector is pulled back by the adjugate of the
  jacobian, and a prescribed normal velocity by the dilation of the boundary,
  since the contravariant Piola transform preserves the normal flux.
*/

Go::SplineCurve* ASMs2Dmx::projectPiolaDirichlet (const DirichletEdge& dedge,
                                                  const RealFunc* sf,
                                                  const VecFunc* vf,
                                                  double time,
                                                  bool tangent) const
{
  const Go::SplineSurface* geo = this->getBasis(ASM::GEOMETRY_BASIS);
  if (!geo || !dedge.curve)
    return nullptr;

  const int ndir = abs(dedge.dir);  // parameter direction of the normal
  const int tdir = 3 - ndir;        // parameter direction along the boundary
  // The degrees of freedom of a div-compatible basis are the components of the
  // reference velocity, one component per basis, so the basis being
  // constrained says which component the prescribed value has to be pulled
  // back to. On a boundary which is constant in the parameter direction of
  // that same basis it is the normal component, otherwise the tangential one.
  const int comp = dedge.basis;
  if (sf && comp != ndir)
  {
    std::cerr <<" *** ASMs2D::projectPiolaDirichlet: A normal velocity was"
              <<" prescribed on basis "<< comp <<", which does not carry the"
              <<" normal component of this boundary."<< std::endl;
    return nullptr;
  }
  // The reference normal points along the parameter direction on the upper
  // boundary and against it on the lower one
  const double nsign = dedge.dir > 0 ? 1.0 : -1.0;

  double par[2] = { 0.0, 0.0 };
  par[ndir-1] = dedge.dir < 0 ? (ndir == 1 ? geo->startparam_u()
                                           : geo->startparam_v())
                              : (ndir == 1 ? geo->endparam_u()
                                           : geo->endparam_v());

  // The prescribed value converted to a coefficient of the reference basis
  std::vector<Go::Point> pts(3);

  // Fit it in the parametric least-squares sense along the boundary. The
  // normal degrees of freedom of a div-compatible basis are fluxes rather
  // than point values, so interpolating the converted values leaves an error
  // in the flux and the discrete field is then not divergence free.
  const Go::BsplineBasis& basis = dedge.curve->basis();
  const int ncoef = basis.numCoefs();
  const int order = basis.order();
  const RealArray knots(basis.begin(),basis.end());

  const int nGP = this->getNoGaussPt(order,true);
  const double* xg = GaussQuadrature::getCoord(nGP);
  const double* wg = GaussQuadrature::getWeight(nGP);
  if (!xg || !wg) return nullptr;

  // The weights of a rational boundary, whose basis the fitted coefficients
  // are the degrees of freedom of
  RealArray weights;
  if (dedge.curve->rational())
  {
    const int dim = dedge.curve->dimension();
    weights.reserve(ncoef);
    for (auto it = dedge.curve->rcoefs_begin(); it != dedge.curve->rcoefs_end(); it += dim+1)
      weights.push_back(*(it+dim));
  }

  // Banded with the order as bandwidth, so keep it sparse
  SparseMatrix A(SparseMatrix::SUPERLU);
  StdVector B(ncoef);
  A.resize(ncoef,ncoef);
  RealArray Nval(2*order), R(order);

  for (size_t is = order-1; is+order < knots.size(); is++)
  {
    const double t0 = knots[is], t1 = knots[is+1];
    if (t1 <= t0) continue; // skip the repeated knots

    const double dt = 0.5*(t1-t0), tm = 0.5*(t1+t0);
    for (int ig = 0; ig < nGP; ig++)
    {
      double t = tm + dt*xg[ig]; // not const, knotIntervalFuzzy may snap it
      double value = 0.0;
      par[tdir-1] = t;
      geo->point(pts,par[0],par[1],1);

      const Vec3 X    = SplineUtils::toVec3(pts[0],nsd);
      const Vec3 dXdu = SplineUtils::toVec3(pts[1],nsd);
      const Vec3 dXdv = SplineUtils::toVec3(pts[2],nsd);

      const Vec4 Xt(X,time,&t);
      if (sf)
      {
          // The prescribed value is the normal velocity itself. The Piola
          // transform preserves the normal flux, u*n*dS = uhat*nhat*dShat, so
          // scaling by the dilation of the boundary gives the coefficient.
          const Vec3& tv = ndir == 1 ? dXdv : dXdu;
          const double dS = tv.length();
          if (dS <= 0.0)
          {
              std::cerr <<" *** ASMs2D::projectPiolaDirichlet: Degenerate boundary"
                        <<" at parameter "<< t << std::endl;
              return nullptr;
          }
          value = nsign * dS * (tangent ? sf->timeDerivative(Xt) : (*sf)(Xt));
      }
      else if (vf)
      {
          // The whole velocity is prescribed, so pull it back to the reference
          // basis and keep the component this basis carries. The adjugate
          // of the jacobian is its inverse times the determinant, which is
          // exactly the factor of the contravariant Piola transform, leaving no
          // determinant and no inverse to compute.
          const Vec3 u = tangent ? vf->timeDerivative(Xt) : (*vf)(Xt);
          value = comp == 1 ? dXdv.y*u.x - dXdv.x*u.y
                            : dXdu.x*u.y - dXdu.y*u.x;
      }
      else
        return nullptr;

      const int ki = basis.knotIntervalFuzzy(t);
      basis.computeBasisValues(t,Nval.data(),1);

      // The basis values of the boundary, rational if it is
      double W = 0.0;
      for (int a = 0; a < order; a++)
      {
        const int ia = ki-order+1+a;
        R[a] = Nval[2*a];
        if (!weights.empty() && ia >= 0 && ia < ncoef)
          R[a] *= weights[ia];
        W += R[a];
      }
      if (!weights.empty() && W > 0.0)
        for (double& Ra : R)
          Ra /= W;

      const double w = dt*wg[ig];
      for (int a = 0; a < order; a++)
      {
        const int ia = ki-order+1+a;
        if (ia < 0 || ia >= ncoef) continue;

        B(1+ia) += R[a]*value*w;
        for (int b = 0; b < order; b++)
        {
          const int ib = ki-order+1+b;
          if (ib >= 0 && ib < ncoef)
            A(1+ia,1+ib) += R[a]*R[b]*w;
        }
      }
    }
  }

  if (!A.solve(B))
  {
    std::cerr <<" *** ASMs2D::projectPiolaDirichlet: Failed to solve the"
              <<" least-squares system."<< std::endl;
    return nullptr;
  }

  return new Go::SplineCurve(ncoef,order,knots.begin(),B.begin(),1);
}
