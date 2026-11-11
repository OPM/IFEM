//==============================================================================
//!
//! \file PiolaOperators.C
//!
//! \date Apr 30 2024
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Various weak, discrete Piola-mapped operators.
//!
//==============================================================================

#include "PiolaOperators.h"
#include "FiniteElement.h"
#include "Tensor.h"
#include "Vec3.h"

#include <utility>


namespace {

void AdvectionConvInt (Matrix& C,
                       const FiniteElement& fe,
                       const Vec3& U, double scale)
{
  const size_t nsd = fe.dNdX.cols();
  Matrix G(nsd, fe.P_contra.dNdX.cols());
  for (size_t l = 1; l <= nsd; ++l)
  {
    for (size_t k = 1; k <= nsd; ++k)
      G.fillRow(k, fe.P_contra.dNdX.getRow((l-1)*nsd+k).ptr());
    C.multiply(fe.P_contra.N, G, true, false, l > 1, U[l-1] * scale * fe.detJxW);
  }
}


//! \brief Contracts the gradient of the mapped basis with a vector.
void GradientDotVector (Matrix& W,
                        const FiniteElement& fe,
                        const Vec3& U)
{
  const size_t nsd = fe.dNdX.cols();
  W.resize(nsd, fe.P_contra.dNdX.cols(), true);
  for (size_t l = 1; l <= nsd; ++l)
    for (size_t k = 1; k <= nsd; ++k)
      for (size_t i = 1; i <= fe.P_contra.dNdX.cols(); ++i)
        W(l,i) += U[k-1] * fe.P_contra.dNdX((l-1)*nsd+k, i);
}



//! \brief Combines terms for interface integrals in a weak form.
void interfaceCombination (Matrix& out,
                           const MxFiniteElement& fe1,
                           const MxFiniteElement& fe2,
                           const Vec3& normal, double w1, double w2)
{
  const size_t nsd = fe1.P_contra.N.rows();
  const size_t n1 = fe1.P_contra.N.cols();
  const size_t n2 = fe2.P_contra.N.cols();

  // Where a column of one side's mapping belongs among the columns of the
  // whole is found by counting the bases past
  std::vector<size_t> at1(n1), at2(n2);
  for (size_t b = 1, c = 0, i1 = 0, i2 = 0; b <= nsd; ++b)
  {
    for (size_t i = 0; i < fe1.basis(b).size(); ++i)
      at1[i1++] = c++;
    for (size_t i = 0; i < fe2.basis(b).size(); ++i)
      at2[i2++] = c++;
  }

  Matrix whole(nsd,n1+n2);
  for (size_t side = 0; side < 2; ++side)
  {
    const MxFiniteElement& fe = side ? fe2 : fe1;
    const std::vector<size_t>& at = side ? at2 : at1;
    const double w = side ? w2 : w1;
    for (size_t c = 0; c < at.size(); ++c)
      for (size_t j = 1; j <= nsd; ++j)
        whole(j,1+at[c]) = w*fe.P_contra.N(j,1+c);
  }

  out.multiply(PiolaOperators::TangentialProjection(normal,nsd),whole);
}

}


void PiolaOperators::Weak::Advection (Matrices& EM,
                                      const FiniteElement& fe,
                                      const Vec3& AC,
                                      const std::array<std::array<int,3>,3>& idx,
                                      double scale,
                                      WeakOperators::ConvectionForm cnvForm)
{
  Matrix A;
  AdvectionConvInt(A, fe, AC, scale);

  const auto [cw, tw] = WeakOperators::FormConvectionWeights(cnvForm);
  Matrix C(A.rows(), A.cols());
  for (size_t i = 1; i <= C.rows(); ++i)
    for (size_t j = 1; j <= C.cols(); ++j)
      C(i,j) = cw*A(i,j) + tw*A(j,i);

  Copy(EM, fe, idx, C);
}


void PiolaOperators::Weak::Convection (Matrices& EM,
                                       const FiniteElement& fe,
                                       const Vec3& U,
                                       const Tensor& dUdX,
                                       const std::array<std::array<int,3>,3>& idx,
                                       double scale,
                                       WeakOperators::ConvectionForm form)
{
  Matrix A;
  AdvectionConvInt(A, fe, U, scale);

  Matrix dudx(dUdX.dim(), dUdX.dim());
  dudx = dUdX;
  Matrix dudxP;
  dudxP.multiply(dudx, fe.P_contra.N);
  Matrix N;
  N.multiply(fe.P_contra.N, dudxP, true, false, false, scale*fe.detJxW);

  Matrix W, M;
  GradientDotVector(W, fe, U);
  M.multiply(W, fe.P_contra.N, true, false, false, scale*fe.detJxW);

  const auto [cw, tw] = WeakOperators::FormConvectionWeights(form);
  Matrix C(A.rows(), A.cols());
  for (size_t i = 1; i <= C.rows(); ++i)
    for (size_t j = 1; j <= C.cols(); ++j)
      C(i,j) = cw*(A(i,j) + N(i,j)) + tw*(A(j,i) + M(i,j));

  Copy(EM, fe, idx, C);
}


void PiolaOperators::Weak::Gradient (Matrices& EM,
                                     const FiniteElement& fe,
                                     const std::array<int,3>& idx,
                                     double scale)
{
  const size_t nsd = fe.dNdX.cols();
  Vector divVel(fe.P_contra.dNdX.cols());
  for (size_t i = 1; i <= fe.P_contra.dNdX.cols(); ++i)
    for (size_t d = 1; d <= nsd; ++d)
      divVel(i) += fe.P_contra.dNdX(1+(d-1)*(nsd+1),i);
  Matrix D;
  D.outer_product(divVel, fe.basis(nsd+1));
  for (size_t j = 1; j <= fe.basis(nsd+1).size(); ++j) {
    size_t ofs = 0;
    for (size_t b = 1; b <= nsd; ++b) {
      for (size_t i = 1; i <= fe.basis(b).size(); ++i)
        EM[idx[b-1]](i,j) -= D(i+ofs,j) * scale * fe.detJxW;
      ofs += fe.basis(b).size();
    }
  }
}


void PiolaOperators::Weak::ItgConstraint (std::vector<Matrix>& EM,
                                          const FiniteElement& fe,
                                          const std::array<int,3>& idx)
{
  const size_t nsd = fe.dNdX.cols();
  size_t ofs = 0;
  for (size_t b = 1; b <= nsd; ++b) {
    Matrix& EMb = EM[idx[b-1]];
    for (size_t i = 1; i <= fe.basis(b).size(); ++i)
      for (size_t k = 1; k <= nsd; ++k)
        EMb(i,k) += fe.P_contra.N(k,ofs+i) * fe.detJxW;
    ofs += fe.basis(b).size();
  }
}


void PiolaOperators::Weak::Laplacian (Matrices& EM,
                                      const FiniteElement& fe,
                                      const std::array<std::array<int,3>,3>& idx,
                                      double scale, bool stress)
{
  Matrix A;
  A.multiply(fe.P_contra.dNdX, fe.P_contra.dNdX, true, false, false, scale*fe.detJxW);
  if (stress) {
    const size_t nsd = fe.dNdX.cols();
    Matrix dPdXT(fe.P_contra.dNdX.rows(), fe.P_contra.dNdX.cols());
    for (size_t d = 1; d <= nsd; ++d)
      for (size_t j = 1; j <= nsd; ++j) {
        const Vector row = fe.P_contra.dNdX.getRow((j-1)*nsd + d);
        dPdXT.fillRow((d-1)*nsd + j, row.ptr());
      }
    A.multiply(fe.P_contra.dNdX, dPdXT, true, false, true, scale*fe.detJxW);
  }
  Copy(EM, fe, idx, A);
}


void PiolaOperators::Weak::LaplacianCoeff (Matrices& EM,
                                           const Matrix& K,
                                           const FiniteElement& fe,
                                           const std::array<std::array<int,3>,3>& idx,
                                           double scale)
{
  // Rows of the Piola gradient are ordered as (derivative direction,
  // component), the row of direction d and component c being (d-1)*nsd+c.
  // The tensor contracts the derivative directions of the test field with
  // those of the trial field, component by component, so it is applied to
  // the directions of each component in turn and the two gradients are then
  // contracted as they are without one.
  const size_t nsd = fe.dNdX.cols();
  Matrix KP(fe.P_contra.dNdX.rows(), fe.P_contra.dNdX.cols());
  for (size_t c = 1; c <= nsd; ++c)
    for (size_t d = 1; d <= nsd; ++d)
    {
      Vector row(fe.P_contra.dNdX.cols());
      for (size_t e = 1; e <= nsd; ++e)
        if (K(d,e) != 0.0)
          row.add(fe.P_contra.dNdX.getRow((e-1)*nsd + c), K(d,e));
      KP.fillRow((d-1)*nsd + c, row.ptr());
    }

  Matrix A;
  A.multiply(fe.P_contra.dNdX, KP, true, false, false, scale*fe.detJxW);
  Copy(EM, fe, idx, A);
}


bool PiolaOperators::Weak::MassCoeff (Matrices& EM,
                                      const Matrix& C,
                                      const FiniteElement& fe,
                                      const std::array<std::array<int,3>,3>& idx,
                                      double scale)
{
  Matrix CP, M;
  CP.multiply(C, fe.P_contra.N);
  M.multiply(fe.P_contra.N, CP, true, false, false, scale*fe.detJxW);
  Copy(EM, fe, idx, M);

  return true;
}


void PiolaOperators::Weak::Mass (Matrices& EM,
                                 const FiniteElement& fe,
                                 const std::array<std::array<int,3>,3>& idx,
                                 double scale)
{
  Matrix M;
  M.multiply(fe.P_contra.N, fe.P_contra.N, true, false, false, scale*fe.detJxW);
  Copy(EM, fe, idx, M);
}


void PiolaOperators::Weak::Source (Vectors& EV, const FiniteElement& fe,
                                   const Vec3& f, const std::array<int,3>& idx,
                                   double scale)
{
  const size_t nsd = fe.dNdX.cols();
  Vector fV(f.ptr(), nsd);
  Vector Mv;
  fe.P_contra.N.multiply(fV, Mv, scale * fe.detJxW, 0.0, true);
  Copy(EV, fe, idx, Mv);
}


void PiolaOperators::Residual::Convection (Vectors& EV, const FiniteElement& fe,
                                           const Vec3& U, const Tensor& dUdX,
                                           const Vec3& UC,
                                           const std::array<int,3>& idx, double scale,
                                           WeakOperators::ConvectionForm form)
{
  const size_t nsd = fe.grad(1).cols();
  const auto [cw, tw] = WeakOperators::FormConvectionWeights(form);

  Vector r(fe.P_contra.dNdX.cols());

  if (cw != 0.0) {
    Matrix C(nsd,1);
    C.fillColumn(1, (dUdX*UC).ptr());
    Matrix T;
    T.multiply(fe.P_contra.N, C, true, false, false, -cw*scale*fe.detJxW);
    r.add(T, 1.0);
  }

  if (tw != 0.0) {
    Tensor UUC(nsd);
    for (size_t l = 1; l <= nsd; ++l)
      for (size_t k = 1; k <= nsd; ++k)
        UUC(k,l) = U[k-1] * UC[l-1];

    Vector diff;
    fe.P_contra.dNdX.multiply(UUC, diff, true);
    r.add(diff, -tw*scale*fe.detJxW);
  }

  Copy(EV, fe, idx, r);
}


void PiolaOperators::Residual::Gradient (Vectors& EV,
                                         const FiniteElement& fe,
                                         const std::array<int,3>& idx, double scale)
{
  const size_t nsd = fe.dNdX.cols();
  Vector divVel(fe.P_contra.dNdX.cols());
  for (size_t i = 1; i <= fe.P_contra.dNdX.cols(); ++i)
    for (size_t d = 1; d <= nsd; ++d)
      divVel(i) += fe.P_contra.dNdX(1+(d-1)*(nsd+1),i) * scale * fe.detJxW;

  Copy(EV, fe, idx, divVel);
}


void PiolaOperators::Residual::Laplacian (Vectors& EV,
                                          const FiniteElement& fe,
                                          const Tensor& dUdX,
                                          const std::array<int,3>& idx,
                                          double scale, bool stress)
{
  Vector diff;
  fe.P_contra.dNdX.multiply(dUdX, diff, true);
  if (stress) {
    Tensor dUdXT(dUdX);
    dUdXT.transpose();
    Vector diffT;
    fe.P_contra.dNdX.multiply(dUdXT, diffT, true);
    diff += diffT;
  }
  diff *= -scale*fe.detJxW;
  Copy(EV, fe, idx, diff);
}


void PiolaOperators::Copy (Matrices& EM,
                           const FiniteElement& fe,
                           const std::array<std::array<int,3>,3>& idx,
                           const Matrix& A)
{
  const size_t nsd = fe.dNdX.cols();
  if (nsd < 1 || nsd > 3)
    return;
  size_t ofs = 1;
  for (size_t b = 1; b <= nsd; ++b) {
    size_t ofs2 = 1;
    for (size_t d = 1; d <= nsd; ++d) {
      if (!EM[idx[b-1][d-1]].empty())
        A.extractBlock(EM[idx[b-1][d-1]], ofs, ofs2, true);
      ofs2 += fe.basis(d).size();
    }
    ofs += fe.basis(b).size();
  }
}


void PiolaOperators::CopyRows (Matrices& EM,
                               const FiniteElement& fe,
                               const std::array<int,3>& idx,
                               const Matrix& A)
{
  size_t ofs = 1;
  const size_t nsd = fe.dNdX.cols();
  for (size_t b = 1; b <= nsd; ++b) {
    A.extractBlock(EM[idx[b-1]], ofs, 1, true);
    ofs += fe.basis(b).size();
  }
}


void PiolaOperators::CopyColumns (Matrices& EM,
                                  const FiniteElement& fe,
                                  const std::array<int,3>& idx,
                                  const Matrix& A)
{
  size_t ofs = 1;
  const size_t nsd = fe.dNdX.cols();
  for (size_t b = 1; b <= nsd; ++b) {
    A.extractBlock(EM[idx[b-1]], 1, ofs, true);
    ofs += fe.basis(b).size();
  }
}


void PiolaOperators::Copy (Vectors& EV,
                           const FiniteElement& fe,
                           const std::array<int,3>& idx,
                           const RealArray& V)
{
  size_t ofs = 0;
  const size_t nsd = fe.dNdX.cols();
  for (size_t b = 1; b <= nsd; ++b) {
    EV[idx[b-1]].add(V, 1.0, ofs);
    ofs += fe.basis(b).size();
  }
}


Matrix PiolaOperators::TangentialProjection (const Vec3& normal, size_t nsd)
{
  Matrix P(nsd,nsd);
  for (size_t i = 1; i <= nsd; ++i) {
    P(i,i) = Real(1);
    for (size_t j = 1; j <= nsd; ++j)
      P(i,j) -= normal[i-1]*normal[j-1];
  }

  return P;
}


void PiolaOperators::InterfaceJump (Matrix& jump,
                                    const MxFiniteElement& fe1,
                                    const MxFiniteElement& fe2,
                                    const Vec3& normal)
{
  interfaceCombination(jump,fe1,fe2,normal,1.0,-1.0);
}


void PiolaOperators::InterfaceMean (Matrix& mean,
                                    const MxFiniteElement& fe1,
                                    const MxFiniteElement& fe2,
                                    const Vec3& normal)
{
  interfaceCombination(mean,fe1,fe2,normal,0.5,0.5);
}
