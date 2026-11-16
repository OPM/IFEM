// $Id$
//==============================================================================
//!
//! \file FiniteElement.C
//!
//! \date Sep 05 2016
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Finite element quantities at an integration point.
//!
//==============================================================================

#include "FiniteElement.h"
#include "BasisFunctionVals.h"
#include "CoordinateMapping.h"
#include "Vec3Oper.h"
#include "IFEM.h"


FiniteElement::FiniteElement (size_t n, size_t i) : ItgPoint(i), N(n), Te(3)
{
  p = q = r = 0;
  age = h = 0.0;
  detJxW = 1.0;
}


std::ostream& FiniteElement::write (std::ostream& os) const
{
  os <<"FiniteElement: iel="<< iel <<" iGP="<< iGP
     <<"\n               p, q, r: "<< p <<" "<< q <<" "<< r
     <<"\n               u, v, w: "<< u <<" "<< v <<" "<< w
     <<"\n               xi, eta, zeta: "<< xi <<" "<< eta <<" "<< zeta
     <<"\n               h, detJxW: "<< h <<" "<< detJxW << std::endl;
  for (size_t n = 0; n < XC.size(); n++)
    os <<"               XC_"<< n+1 <<": "<< XC[n] << std::endl;
  if (!N.empty())      os <<"N:"<< N;
  if (!dNdX.empty())   os <<"dNdX:"<< dNdX;
  if (!d2NdX2.empty()) os <<"d2NdX2: "<< d2NdX2;
  if (!d3NdX3.empty()) os <<"d3NdX3: "<< d3NdX3;
  if (!G.empty())      os <<"G:"<< G;
  if (!H.empty())      os <<"H:"<< H;
  if (!P_contra.N.empty())    os <<"P_contra:"<< P_contra.N;
  if (!P_contra.dNdX.empty()) os <<"dP_contra/dX:"<< P_contra.dNdX;
  if (!P_co.N.empty())        os <<"P_co:"<< P_co.N;
  if (!P_co.dNdX.empty())     os <<"dP_co/dX:"<< P_co.dNdX;
  if (!Navg.empty())   os <<"Navg:"<< Navg;
  if (!Xn.empty())     os <<"Xn:"<< Xn;
  if (!Te.isZero(0.0)) os <<"Te:\n"<< Te;
  for (size_t i = 0; i < Tn.size(); i++)
    os <<"Tn_"<< i+1 <<":\n"<< Tn[i];
  for (size_t j = 0; j < En.size(); j++)
    os <<"En_"<< j+1 <<": "<< En[j] << std::endl;
  return os;
}


bool FiniteElement::Jacobian (Matrix& Jac, const Matrix& Xnod,
                              const Matrix& dNdu)
{
  detJxW = utl::Jacobian(Jac,dNdX,Xnod,dNdu);
  if (detJxW > 0.0) return true;

  IFEM::cout <<"  ** Non-positive Jacobian |J|="<< detJxW
             <<" at itg.point "<< iGP <<" in element "<< iel << std::endl;
  return false;
}


MxFiniteElement::MxFiniteElement (const std::vector<size_t>& n, size_t ip)
  : FiniteElement(n.front(),ip)
{
  M.resize(n.size()-1);
  for (size_t b = 1; b < n.size(); b++)
    M[b-1].resize(n[b]);

  dMdX.resize(M.size());
  d2MdX2.resize(M.size());
  d3MdX3.resize(M.size());
}


std::ostream& MxFiniteElement::write (std::ostream& os) const
{
  this->FiniteElement::write(os);
  for (size_t b = 0; b < M.size(); b++)
  {
    os <<"Basis "<< b+2 <<":\n";
    if (!M[b].empty())      os <<"N:"<< M[b];
    if (!dMdX[b].empty())   os <<"dNdX:"<< dMdX[b];
    if (!d2MdX2[b].empty()) os <<"d2NdX2: "<< d2MdX2[b];
    if (!d3MdX3[b].empty()) os <<"d3NdX3: "<< d3MdX3[b];
  }
  return os;
}


/*!
  This method also calculates the first-derivatives of the basis functions
  with respect to the Cartesian coordinates, using the same geometry mapping
  for all bases.
*/

bool MxFiniteElement::Jacobian (Matrix& Jac, const Matrix& Xnod,
                                unsigned short int gBasis,
                                const BasisValuesPtrs& bfs)
{
  const bool separateGeometry = bfs.size() > this->getNoBasis();
  if (separateGeometry)
    gBasis = bfs.size();

  // Make sure we point to a valid matrix with separate geometry,
  // even if it is not used
  detJxW = utl::Jacobian(Jac, this->grad(separateGeometry ? 1 : gBasis), Xnod,
                         bfs[gBasis-1]->dNdu, !separateGeometry);

  for (size_t b = 1; b <= this->getNoBasis(); b++)
    if (b != gBasis || separateGeometry)
      this->grad(b).multiply(bfs[b-1]->dNdu, Jac);

  if (detJxW > 0.0) return true;

  IFEM::cout <<"  ** Non-positive Jacobian |J|="<< detJxW
             <<" at itg.point "<< iGP <<" in element "<< iel << std::endl;
  return false;
}


/*!
  If the input argument \a nBasis is half (or less than half) of the size of
  the internal basis function value array, it is used to flag that we are doing
  element interface terms, and the basis function values of both elements
  sharing the interface are stored internally. If \a nBasis is zero (default),
  it is reset to the size of the \a dNxdu argument, which will fit normal cases.
*/

double MxFiniteElement::Jacobian (Matrix& Jac, Vec3& n,
                                  const Matrix& Xnod,
                                  unsigned short int gBasis,
                                  const BasisValuesPtrs& bfs,
                                  size_t t1, size_t t2, size_t nBasis,
                                  const Matrix* Xnod2)
{
  double detJ = 0.0;

  if (nBasis == 0)
    nBasis = bfs.size();

  const bool separateGeometry = nBasis > this->getNoBasis();
  if (separateGeometry)
    gBasis = nBasis;

  Matrix dummy;
  if (2*nBasis <= this->getNoBasis())
  {
    // We are are doing interface terms, evaluate for the second element first
    detJxW = utl::Jacobian(Jac, n, this->grad(nBasis+gBasis),
                           Xnod2 ? *Xnod2 : Xnod,
                           bfs[nBasis+gBasis-1]->dNdu, t1, t2);

    for (size_t b = 1; b <= nBasis; ++b)
      if (b != gBasis)
        this->grad(nBasis+b).multiply(bfs[nBasis+b-1]->dNdu,Jac);
  }
  else if (separateGeometry)
    nBasis = this->getNoBasis();

  Matrix& dX = separateGeometry ? dummy : this->grad(gBasis);
  detJxW = utl::Jacobian(Jac,n,dX,Xnod,bfs[gBasis-1]->dNdu,t1,t2,&detJ);

  for (size_t b = 1; b <= nBasis; ++b)
    if (b != gBasis || separateGeometry)
      this->grad(b).multiply(bfs[b-1]->dNdu,Jac);

  if (detJxW > 0.0) return detJ;

  IFEM::cout <<"  ** Non-positive Jacobian |J|="<< detJxW
             <<" at itg.point "<< iGP <<" in element "<< iel << std::endl;
  return -1.0;
}


/*!
  This method also calculates the second-derivatives of the basis functions
  with respect to the Cartesian coordinates, using the same geometry mapping
  for all bases.
*/

bool MxFiniteElement::Hessian (Matrix3D& Hess, const Matrix& Jac,
                               const Matrix& Xnod,
                               unsigned short int gBasis,
                               const BasisValuesPtrs& bfs)
{
  const bool separateGeometry = bfs.size() > this->getNoBasis();
  bool ok;
  if (separateGeometry)
    ok = Hess.multiply(Xnod, bfs.back()->d2Ndu2);
  else
    ok = utl::Hessian(Hess, this->hess(gBasis), Jac, Xnod,
                      bfs[gBasis-1]->d2Ndu2,
                      this->grad(gBasis));

  for (size_t b = 1; b <= this->getNoBasis() && ok; b++)
    if (b != gBasis || separateGeometry)
      ok = utl::Hessian(Hess, this->hess(b), Jac, Xnod,
                        bfs[b-1]->d2Ndu2,
                        this->grad(b), false);

  return ok;
}


void MxFiniteElement::piolaMapping (const Matrix& Ji,
                                    const Matrix& Xnod,
                                    const BasisValuesPtrs& bfs,
                                    bool contravariant, bool covariant)
{
  Matrix J;
  J.multiply(Xnod,bfs.back()->dNdu);
  Matrix3D H;
  H.multiply(Xnod,bfs.back()->d2Ndu2);

  if (contravariant)
  {
    this->piolaBasis(detJxW, J);
    this->piolaGradient(detJxW, J, Ji, H, bfs);
  }

  if (covariant)
  {
    this->covariantPiolaBasis(Ji);
    this->covariantPiolaGradient(Ji, H, bfs);
  }
}


/*!
  The parametric basis functions are collected into a matrix with one
  column per function, where function \a i of basis \a b only has
  the parametric component \a b.
*/

static Matrix parametricBasis (const MxFiniteElement& fe, size_t dim)
{
  size_t np = 0;
  for (size_t b = 1; b <= dim; ++b)
    np += fe.basis(b).size();

  Matrix Ntmp(dim,np);
  size_t k = 1;
  for (size_t b = 1; b <= dim; ++b)
    for (size_t i = 1; i <= fe.basis(b).size(); ++i, ++k)
      Ntmp(b,k) = fe.basis(b)(i);

  return Ntmp;
}


/*!
  The contravariant mapping is \f$ {\bf N} = \frac{1}{|J|} J \hat{\bf N} \f$.
*/

void MxFiniteElement::piolaBasis (const double detJ, const Matrix& J)
{
  P_contra.N.multiply(J,parametricBasis(*this,J.rows()),
                      false,false,false,1.0/detJ);
}


/*!
  The covariant mapping is \f$ {\bf N} = J^{-T} \hat{\bf N} \f$.
*/

void MxFiniteElement::covariantPiolaBasis (const Matrix& Ji)
{
  P_co.N.multiply(Ji,parametricBasis(*this,Ji.rows()),true);
}


void MxFiniteElement::piolaGradient (const double detJ,
                                     const Matrix& J, const Matrix& Ji,
                                     const Matrix3D& H,
                                     const BasisValuesPtrs& bfs)
{
  size_t np = 0, dim = J.rows();
  for (size_t b = 1; b <= dim; ++b)
    np += this->basis(b).size();

  Matrix& dPdX = P_contra.dNdX;
  dPdX.resize(dim*dim,np);

  Matrices dJdX;
  Vector dDetdX;
  utl::JacobianGradient(Ji,H,dJdX);
  utl::detJacGradient(J,Ji,H,dDetdX);

  std::vector<Matrix> Ptmp(dim);
  for (size_t i = 0; i < dim; ++i)
  {
    Ptmp[i] = dJdX[i];
    Ptmp[i] *= 1.0 / detJ;
    Ptmp[i].add(J, -dDetdX[i] / (detJ * detJ));
  }

  size_t k = 0;
  for (size_t b = 1; b <= dim; k += this->basis(b).size(), ++b)
    for (size_t i = 1; i <= this->basis(b).size(); ++i)
    {
      Vector bf(dim);
      Matrix dBf(dim,dim);
      bf(b) = this->basis(b)(i);
      for (size_t j = 1; j <= dim; ++j)
        dBf(b,j) = bfs[b-1]->dNdu(i,j);
      for (size_t d = 0; d < dim; ++d)
      {
        Vector tmp(dim), res(dim);
        dBf.multiply(Ji.getColumn(d+1),tmp);
        J.multiply(tmp, res, 1.0/detJ);
        Ptmp[d].multiply(bf, res, false, 1);
        for (size_t j = 1; j <= dim; ++j)
          dPdX(d*dim+j,k+i) = res(j);
      }
    }
}


/*!
  The derivatives of the covariant mapping follow from
  \f$ \frac{\partial J^{-1}}{\partial X_d} =
  -J^{-1} \frac{\partial J}{\partial X_d} J^{-1} \f$.
*/

void MxFiniteElement::covariantPiolaGradient (const Matrix& Ji,
                                              const Matrix3D& H,
                                              const BasisValuesPtrs& bfs)
{
  size_t np = 0, dim = Ji.rows();
  for (size_t b = 1; b <= dim; ++b)
    np += this->basis(b).size();

  Matrix& dPdX = P_co.dNdX;
  dPdX.resize(dim*dim,np);

  Matrices dJdX;
  utl::JacobianGradient(Ji,H,dJdX);

  // The derivatives of the transposed inverse Jacobian
  std::vector<Matrix> dJiTdX(dim);
  for (size_t d = 0; d < dim; ++d)
  {
    Matrix tmp;
    tmp.multiply(dJdX[d],Ji,true,true);
    dJiTdX[d].multiply(Ji,tmp,true,false,false,-1.0);
  }

  size_t k = 0;
  for (size_t b = 1; b <= dim; k += this->basis(b).size(), ++b)
    for (size_t i = 1; i <= this->basis(b).size(); ++i)
    {
      Vector bf(dim);
      Matrix dBf(dim,dim);
      bf(b) = this->basis(b)(i);
      for (size_t j = 1; j <= dim; ++j)
        dBf(b,j) = bfs[b-1]->dNdu(i,j);
      for (size_t d = 0; d < dim; ++d)
      {
        Vector tmp(dim), res(dim);
        dBf.multiply(Ji.getColumn(d+1),tmp);
        Ji.multiply(tmp, res, true);
        dJiTdX[d].multiply(bf, res, false, 1);
        for (size_t j = 1; j <= dim; ++j)
          dPdX(d*dim+j,k+i) = res(j);
      }
    }
}


/*!
  Both mappings are of the form \f$ {\bf N} = A(\xi) \hat{\bf N} \f$, with
  \f$ A = \frac{1}{|J|} J \f$ for the contravariant mapping and
  \f$ A = J^{-T} \f$ for the covariant one. The mapped functions are
  differentiated twice in parameter space by the product rule,
  \f[ w_{,kl} = A_{,kl} \hat{N} + A_{,k} \hat{N}_{,l} + A_{,l} \hat{N}_{,k}
      + A \hat{N}_{,kl} \f]
  and then mapped to Cartesian coordinates through
  \f[ \frac{\partial^2 w}{\partial X_a \partial X_b} =
      w_{,kl} \frac{\partial\xi_k}{\partial X_a}
              \frac{\partial\xi_l}{\partial X_b}
    + w_{,k} \frac{\partial^2\xi_k}{\partial X_a \partial X_b},
    \quad
    \frac{\partial^2\xi_k}{\partial X_a \partial X_b} =
    -\frac{\partial\xi_k}{\partial X_m} X_{m,pq}
     \frac{\partial\xi_p}{\partial X_a} \frac{\partial\xi_q}{\partial X_b}. \f]
  The derivatives of \a A need those of the geometry up to the third order.
  Each reference function has a single non-zero component, that of its basis,
  so a function of basis \a c only involves column \a c of \a A.
*/

bool MxFiniteElement::piolaHessian (const Matrix& Ji, const Matrix& Xnod,
                                    const BasisValuesPtrs& bfs,
                                    bool contravariant, bool covariant)
{
  const size_t dim = Ji.rows();
  const BasisFunctionVals& geo = *bfs.back();
  if (geo.d3Ndu3.empty() || geo.d3Ndu3.dim(4) < dim) {
    std::cerr <<" *** MxFiniteElement::piolaHessian: Third derivatives of the"
              <<" geometry basis are required."<< std::endl;
    return false;
  }
  for (size_t b = 1; b <= dim; ++b)
    if (bfs[b-1]->d2Ndu2.empty()) {
      std::cerr <<" *** MxFiniteElement::piolaHessian: Second derivatives of"
                <<" basis "<< b <<" are required."<< std::endl;
      return false;
    }

  // Flat indexing of the small dense arrays, 0-based
  auto i2 = [dim](size_t i, size_t j) { return i*dim + j; };
  auto i3 = [dim](size_t i, size_t j, size_t k) { return (i*dim + j)*dim + k; };
  auto i4 = [dim](size_t i, size_t j, size_t k, size_t l)
  { return ((i*dim + j)*dim + k)*dim + l; };

  // The geometry derivatives, J(i,k) = X_i,k, dJ(i,k,l) = X_i,kl and
  // d2J(i,k,l,m) = X_i,klm, and the inverse Jacobian G(k,a) = dxi_k/dX_a
  const size_t nGeo = Xnod.cols();
  std::vector<double> J(dim*dim,0.0), dJ(dim*dim*dim,0.0), d2J(dim*dim*dim*dim,0.0);
  std::vector<double> G(dim*dim);
  for (size_t i = 0; i < dim; ++i)
  {
    for (size_t k = 0; k < dim; ++k)
    {
      G[i2(i,k)] = Ji(i+1,k+1);
      for (size_t n = 1; n <= nGeo; ++n)
      {
        const double x = Xnod(i+1,n);
        J[i2(i,k)] += x*geo.dNdu(n,k+1);
        for (size_t l = 0; l < dim; ++l)
        {
          dJ[i3(i,k,l)] += x*geo.d2Ndu2(n,k+1,l+1);
          for (size_t m = 0; m < dim; ++m)
            d2J[i4(i,k,l,m)] += x*geo.d3Ndu3(n,k+1,l+1,m+1);
        }
      }
    }
  }

  // The second derivatives of the parameters w.r.t. the coordinates
  std::vector<double> d2xi(dim*dim*dim,0.0);
  for (size_t k = 0; k < dim; ++k)
    for (size_t a = 0; a < dim; ++a)
      for (size_t b = 0; b < dim; ++b)
        for (size_t m = 0; m < dim; ++m)
          for (size_t p = 0; p < dim; ++p)
            for (size_t q = 0; q < dim; ++q)
              d2xi[i3(k,a,b)] -= G[i2(k,m)]*dJ[i3(m,p,q)]*G[i2(p,a)]*G[i2(q,b)];

  // The parametric derivatives of the inverse of J, which is G,
  // dG_k = -G J_k G and dG_kl = -dG_l J_k G - G J_kl G - G J_k dG_l
  std::vector<double> dG(dim*dim*dim,0.0), d2G(dim*dim*dim*dim,0.0);
  for (size_t c = 0; c < dim; ++c)
    for (size_t i = 0; i < dim; ++i)
      for (size_t k = 0; k < dim; ++k)
        for (size_t m = 0; m < dim; ++m)
          for (size_t n = 0; n < dim; ++n)
            dG[i3(c,i,k)] -= G[i2(c,m)]*dJ[i3(m,n,k)]*G[i2(n,i)];
  for (size_t c = 0; c < dim; ++c)
    for (size_t i = 0; i < dim; ++i)
      for (size_t k = 0; k < dim; ++k)
        for (size_t l = 0; l < dim; ++l)
          for (size_t m = 0; m < dim; ++m)
            for (size_t n = 0; n < dim; ++n)
              d2G[i4(c,i,k,l)] -= dG[i3(c,m,l)]*dJ[i3(m,n,k)]*G[i2(n,i)]
                                + G[i2(c,m)]*d2J[i4(m,n,k,l)]*G[i2(n,i)]
                                + G[i2(c,m)]*dJ[i3(m,n,k)]*dG[i3(n,i,l)];

  // The mapping A(i,c) and its parametric derivatives dA(i,c,k), d2A(i,c,k,l)
  std::vector<double> A(dim*dim), dA(dim*dim*dim), d2A(dim*dim*dim*dim);
  auto mapped = [&](PiolaBasis& P)
  {
    size_t np = 0;
    for (size_t b = 1; b <= dim; ++b)
      np += this->basis(b).size();
    P.d2NdX2.resize(dim*dim*dim,np,true);

    std::vector<double> C0(dim*dim*dim), C1(dim*dim*dim*dim), C2(dim*dim);
    size_t col = 0;
    for (size_t c = 0; c < dim; ++c)
    {
      // The parts of the Hessian of column c of A, which multiply the value,
      // the parametric gradient and the mapped reference Hessian of a function:
      // H(i,a,b) = C0(i,a,b) N + C1(i,a,b,m) N_,m + A(i,c) G(k,a) G(l,b) N_,kl
      for (size_t i = 0; i < dim; ++i)
        for (size_t a = 0; a < dim; ++a)
          for (size_t b = 0; b < dim; ++b)
          {
            double h0 = 0.0;
            for (size_t k = 0; k < dim; ++k)
            {
              h0 += dA[i3(i,c,k)]*d2xi[i3(k,a,b)];
              for (size_t l = 0; l < dim; ++l)
                h0 += d2A[i4(i,c,k,l)]*G[i2(k,a)]*G[i2(l,b)];
            }
            C0[i3(i,a,b)] = h0;
            for (size_t m = 0; m < dim; ++m)
            {
              double h1 = A[i2(i,c)]*d2xi[i3(m,a,b)];
              for (size_t k = 0; k < dim; ++k)
                h1 += dA[i3(i,c,k)]*(G[i2(k,a)]*G[i2(m,b)] + G[i2(m,a)]*G[i2(k,b)]);
              C1[i4(i,a,b,m)] = h1;
            }
          }

      const BasisFunctionVals& ref = *bfs[c];
      const Vector& Nhat = this->basis(c+1);
      for (size_t f = 1; f <= Nhat.size(); ++f)
      {
        ++col;
        // The reference Hessian of this function mapped to Cartesian space
        for (size_t a = 0; a < dim; ++a)
          for (size_t b = 0; b < dim; ++b)
          {
            double h = 0.0;
            for (size_t k = 0; k < dim; ++k)
              for (size_t l = 0; l < dim; ++l)
                h += ref.d2Ndu2(f,k+1,l+1)*G[i2(k,a)]*G[i2(l,b)];
            C2[i2(a,b)] = h;
          }
        for (size_t a = 0; a < dim; ++a)
          for (size_t b = 0; b < dim; ++b)
            for (size_t i = 0; i < dim; ++i)
            {
              double h = C0[i3(i,a,b)]*Nhat(f) + A[i2(i,c)]*C2[i2(a,b)];
              for (size_t m = 0; m < dim; ++m)
                h += C1[i4(i,a,b,m)]*ref.dNdu(f,m+1);
              P.d2NdX2(i3(a,b,i)+1,col) = h;
            }
      }
    }
  };

  if (contravariant)
  {
    // A = J/d, with d the determinant of J, whose parametric derivatives are
    // d_k = d tr(G J_k) and d_kl = d_l tr(G J_k) + d tr(dG_l J_k + G J_kl)
    const double d = detJxW;
    std::vector<double> t(dim,0.0), dd(dim), d2d(dim*dim,0.0);
    for (size_t k = 0; k < dim; ++k)
      for (size_t c = 0; c < dim; ++c)
        for (size_t i = 0; i < dim; ++i)
          t[k] += G[i2(c,i)]*dJ[i3(i,c,k)];
    for (size_t k = 0; k < dim; ++k)
      dd[k] = d*t[k];
    for (size_t k = 0; k < dim; ++k)
      for (size_t l = 0; l < dim; ++l)
      {
        double s = 0.0;
        for (size_t c = 0; c < dim; ++c)
          for (size_t i = 0; i < dim; ++i)
            s += dG[i3(c,i,l)]*dJ[i3(i,c,k)] + G[i2(c,i)]*d2J[i4(i,c,k,l)];
        d2d[i2(k,l)] = dd[l]*t[k] + d*s;
      }

    for (size_t i = 0; i < dim; ++i)
      for (size_t c = 0; c < dim; ++c)
      {
        const double a = J[i2(i,c)];
        A[i2(i,c)] = a/d;
        for (size_t k = 0; k < dim; ++k)
        {
          const double da = dJ[i3(i,c,k)];
          dA[i3(i,c,k)] = da/d - a*dd[k]/(d*d);
          for (size_t l = 0; l < dim; ++l)
            d2A[i4(i,c,k,l)] = d2J[i4(i,c,k,l)]/d
                             - (da*dd[l] + dJ[i3(i,c,l)]*dd[k])/(d*d)
                             - a*d2d[i2(k,l)]/(d*d)
                             + 2.0*a*dd[k]*dd[l]/(d*d*d);
        }
      }

    mapped(P_contra);
  }

  if (covariant)
  {
    // A = G^T
    for (size_t i = 0; i < dim; ++i)
      for (size_t c = 0; c < dim; ++c)
      {
        A[i2(i,c)] = G[i2(c,i)];
        for (size_t k = 0; k < dim; ++k)
        {
          dA[i3(i,c,k)] = dG[i3(c,i,k)];
          for (size_t l = 0; l < dim; ++l)
            d2A[i4(i,c,k,l)] = d2G[i4(c,i,k,l)];
        }
      }

    mapped(P_co);
  }

  return true;
}
