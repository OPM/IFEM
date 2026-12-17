// $Id$
//==============================================================================
//!
//! \file MixedJumpIntegrand.h
//!
//! \date Oct 25 2026
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Integrand for tests of interface integrals of mixed patches.
//!
//==============================================================================

#ifndef _MIXED_JUMP_INTEGRAND_H
#define _MIXED_JUMP_INTEGRAND_H

#include "ASMbase.h"
#include "ElmMats.h"
#include "FiniteElement.h"
#include "GlobalIntegral.h"
#include "IntegrandBase.h"
#include "TimeDomain.h"
#include "Vec3.h"

#include "Catch2Support.h"

#include <cmath>
#include <functional>
#include <map>


/*!
  \brief Integrates the squared jump of the normal derivative of a field on
  the first basis of a mixed element over its interfaces.
*/

class MixedJumpIntegrand : public IntegrandBase
{
public:
  //! \brief The constructor sets the number of spatial dimensions.
  explicit MixedJumpIntegrand(unsigned short int n) : IntegrandBase(n) {}

  //! \brief Returns the integrand type.
  int getIntegrandType() const override { return INTERFACE_TERMS; }

  using IntegrandBase::getLocalIntegral;
  //! \brief Returns a scalar element vector.
  LocalIntegral* getLocalIntegral(const std::vector<size_t>&,
                                  size_t, bool) const override
  {
    ElmMats* result = new ElmMats();
    result->resize(0,1);
    result->b[0].resize(1);
    return result;
  }

  using IntegrandBase::initElement;
  //! \brief Sets the field values of the element nodes.
  bool initElement(const IntVec& MNPC, const std::vector<size_t>&,
                   const std::vector<size_t>&, LocalIntegral& elmInt) override
  {
    Vector v;
    for (int n : MNPC)
      v.push_back(std::sin(1.0 + 0.3*n) + 0.2*std::cos(0.7*n));
    elmInt.vec = { v };
    return true;
  }

  //! \brief Sets the field values of the element nodes.
  bool initElement(const IntVec& MNPC, const MxFiniteElement&,
                   const std::vector<size_t>& elem_sizes,
                   const std::vector<size_t>& basis_sizes,
                   LocalIntegral& elmInt) override
  {
    return this->initElement(MNPC,elem_sizes,basis_sizes,elmInt);
  }

  using IntegrandBase::evalBouMx;
  //! \brief Evaluates the integrand at an interface point.
  bool evalBouMx(LocalIntegral& elmInt, const MxFiniteElement& fe1,
                 const MxFiniteElement& fe2,
                 const Vec3&, const Vec3& normal) const override
  {
    // This element, then the neighbor, whose vectors follow
    double jump = 0.0;
    for (size_t side = 0; side < 2; side++)
    {
      const Vector& v = elmInt.vec[side*elmInt.vec.size()/2];
      const Matrix& dNdX = (side ? fe2 : fe1).grad(1);
      for (size_t n = 1; n <= dNdX.rows(); n++)
        for (size_t k = 1; k <= dNdX.cols(); k++)
          jump += (side ? -1.0 : 1.0) * dNdX(n,k)*v(n)*normal[k-1];
    }

    static_cast<ElmMats&>(elmInt).b[0](1) += jump*jump*fe1.detJxW;
    return true;
  }
};


/*!
  \brief Keeps the scalar element integrals by element number.
*/

class ElementValues : public GlobalIntegral
{
public:
  //! \brief Stores the element value.
  bool assemble(const LocalIntegral* elmObj, int elmId) override
  {
    values[elmId] = static_cast<const ElmMats*>(elmObj)->b[0](1);
    return true;
  }

  std::map<int,double> values; //!< The element values
};


//! \brief Checks that a continuously differentiable field has no jumps in
//! its normal derivative over the element interfaces of a mixed patch.
inline void checkNoJumps(ASMbase& pch, const ASM::InterfaceChecker& iChk)
{
  MixedJumpIntegrand itg(pch.getNoSpaceDim());
  ElementValues jumps;
  REQUIRE(pch.integrate(itg,jumps,TimeDomain(),iChk));
  REQUIRE(jumps.values.size() == pch.getNoElms());
  for (const std::pair<const int,double>& elm : jumps.values)
  {
    INFO("element " << elm.first);
    CHECK(elm.second < 1e-20);
  }
}


/*!
  \brief Checks the element data of both sides at the interface points of a
  mixed patch.
*/

class MixedPointIntegrand : public MixedJumpIntegrand
{
public:
  //! \brief Parameter bounds {umin,umax,vmin,vmax[,wmin,wmax]} of an element.
  using Bounds = std::function<void(int,double*)>;

  //! \brief The constructor sets the patch and its element bounds.
  MixedPointIntegrand(const ASMbase& p, const Bounds& b)
    : MixedJumpIntegrand(p.getNoSpaceDim()), pch(p), bounds(b) {}

  using MixedJumpIntegrand::evalBouMx;
  //! \brief Checks the element data at an interface point.
  bool evalBouMx(LocalIntegral& elmInt, const MxFiniteElement& fe1,
                 const MxFiniteElement& fe2,
                 const Vec3& X, const Vec3& normal) const override
  {
    for (const MxFiniteElement* fe : { &fe1, &fe2 })
    {
      // The element is given by its global number
      const size_t iel = pch.getElmIndex(fe->iel);
      REQUIRE(iel > 0);
      ages.push_back(fe->age);

      // The local coordinates map to the parameters of the point
      double ub[6];
      bounds(iel,ub);
      const double par[3] = { fe->u, fe->v, fe->w };
      const double loc[3] = { fe->xi, fe->eta, fe->zeta };
      for (size_t d = 0; d < nsd; d++)
      {
        const double p = ub[2*d] + 0.5*(loc[d]+1.0)*(ub[2*d+1]-ub[2*d]);
        CHECK_THAT(p, WithinAbs(par[d], 1e-12));
      }
    }
    REQUIRE(fe1.iel != fe2.iel);

    return this->MixedJumpIntegrand::evalBouMx(elmInt,fe1,fe2,X,normal);
  }

  mutable std::vector<double> ages; //!< Element ages at the points

private:
  const ASMbase& pch; //!< The patch integrated over
  Bounds bounds;      //!< Parameter bounds of an element by local index
};


//! \brief Checks the element numbers, ages and local coordinates of both
//! sides at the interface points of a mixed patch.
//! \param pch The patch, numbered after another so its global element
//! numbers differ from its local ones
//! \param iChk The interface checker of the patch
//! \param bounds Parameter bounds of an element by local index
//! \param age The expected element age, negative to only compare the sides
inline void checkInterfacePoints(ASMbase& pch,
                                 const ASM::InterfaceChecker& iChk,
                                 const MixedPointIntegrand::Bounds& bounds,
                                 double age)
{
  MixedPointIntegrand itg(pch,bounds);
  ElementValues values;
  TimeDomain time;
  time.t = 1.5;
  REQUIRE(pch.integrate(itg,values,time,iChk));

  // The element integrals are assembled by their global numbers
  REQUIRE(values.values.size() == pch.getNoElms());
  for (const std::pair<const int,double>& elm : values.values)
    REQUIRE(pch.getElmIndex(elm.first) > 0);

  REQUIRE(!itg.ages.empty());
  for (double a : itg.ages)
    REQUIRE(a == (age < 0.0 ? itg.ages.front() : age));
}

#endif
