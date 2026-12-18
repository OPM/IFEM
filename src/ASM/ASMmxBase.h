// $Id$
//==============================================================================
//!
//! \file ASMmxBase.h
//!
//! \date Dec 28 2010
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Base class for spline-based mixed finite element assembly drivers.
//!
//==============================================================================

#ifndef _ASM_MX_BASE_H
#define _ASM_MX_BASE_H

#include "MatVec.h"
#include <memory>

namespace Go {
  class SplineSurface;
  class SplineVolume;
}

namespace SplineUtils {
  enum class AdjustOp;
}


/*!
  \brief Base class for spline-based mixed finite element assembly drivers.
*/

class ASMmxBase
{
protected:
  //! \brief The constructor sets the number of field variables.
  //! \param[in] n_f Number of nodal variables in each field
  explicit ASMmxBase(const std::vector<unsigned char>& n_f) : nfx(n_f) {}

  //! \brief Initializes the patch level MADOF array.
  //! \param[in] MLGN Matrix of local-to-global node numbers
  //! \param[out] sysMadof System-level matrix of accumulated DOFs
  void initMx(const std::vector<int>& MLGN, const int* sysMadof);

  //! \brief Extracts nodal results for this patch from the global vector.
  //! \param[in] glbVec Global solution vector in DOF-order
  //! \param[out] nodVec Nodal result vector for this patch
  //! \param[in] basis Which basis to extract the nodal values for
  void extractNodeVecMx(const RealArray& glbVec, RealArray& nodVec,
                        int basis) const;

  //! \brief Injects nodal results for this patch into a global vector.
  //! \param[out] glbVec Global solution vector in DOF-order
  //! \param[in] nodVec Nodal result vector for this patch
  //! \param[in] basis Which basis to inject the nodal values for
  void injectNodeVecMx(RealArray& glbVec, const RealArray& nodVec,
                       int basis) const;

  //! \brief Extracts the primary solution field at the specified nodes.
  //! \param[out] sField Solution field
  //! \param[in] locSol Solution vector local to current patch
  //! \param[in] nodes 1-based local node numbers to extract solution for
  bool getSolutionMx(Matrix& sField, const Vector& locSol,
                     const std::vector<int>& nodes) const;

public:
  //! \brief Enum defining available mixed formulation types.
  enum MixedType {
    NONE = 0,                  //!< No Mixed formulation
    FULL_CONT_RAISE_BASIS1,    //!< Full continuity, raise order and use as basis 1
    REDUCED_CONT_RAISE_BASIS1, //!< Reduced continuity, raise order and use as basis 1
    FULL_CONT_RAISE_BASIS2,    //!< Full continuity, raise order and use as basis 2
    REDUCED_CONT_RAISE_BASIS2, //!< Reduced continuity, raise order and use as basis 2
    LOWER_ORDER,               //!< Single basis one degree lower than the geometry
    CURL_COMPATIBLE,           //!< Curl-compatible space for electromagnetic problems
    DIV_COMPATIBLE,            //!< Div-compatible space for incompressible problems
    SUBGRID,                   //!< Sub-grid spaces
  };

  //! \brief Returns \e true if the mixed bases span a div- or curl-compatible space.
  bool compatibleSpace() const
  {
    return myType == DIV_COMPATIBLE || myType == CURL_COMPATIBLE;
  }

  //! \brief Returns \e true if the geometry basis is not one of the FE bases.
  bool separateGeometryBasis() const
  {
    return myType >= LOWER_ORDER && myType <= DIV_COMPATIBLE;
  }

  static MixedType Type; //!< Type of mixed formulation used
  static bool includeExtra; //!< True to include extra basis (geometry/projection) as FE basis

  //! \brief Returns \e true if a mixed basis is continuous across an interface.
  //! \param[in] basis 1-based basis index
  //! \param[in] nsd Number of space dimensions
  bool continuousBasis(size_t basis, size_t nsd) const
  { return !this->compatibleSpace() || basis <= nsd; }

  //! \brief Returns \e true if a mixed basis is continuous over a boundary.
  //! \param[in] lIndex Local index of the boundary edge or face
  //! \param[in] basis 1-based basis index
  //! \param[in] nsd Number of space dimensions
  bool continuousOverBoundary(int lIndex, size_t basis, size_t nsd) const
  {
    if (!this->compatibleSpace() || basis > nsd)
      return this->continuousBasis(basis,nsd);

    const size_t through = (lIndex%10 + 1)/2;
    return myType == DIV_COMPATIBLE ? basis == through : basis != through;
  }

protected:
  typedef std::vector<std::shared_ptr<Go::SplineSurface>> SurfaceVec; //!< Convenience type
  typedef std::vector<std::shared_ptr<Go::SplineVolume>> VolumeVec; //!< Convenience type

  //! \brief Establish mixed bases in 2D.
  //! \param[in] surf The base basis to use
  //! \param[in] type The type of bases to establish
  //! \return Vector with bases
  SurfaceVec establishBases(Go::SplineSurface* surf, MixedType type);

  //! \brief Establish mixed bases in 3D.
  //! \param[in] svol The base basis to use
  //! \param[in] type The type of bases to establish
  //! \return Vector with bases
  VolumeVec establishBases(Go::SplineVolume* svol, MixedType type);

  //! \brief Returns a C^p-1 basis of one degree higher than \a *surf.
  //! \param[in] surf The basis to adjust
  //! \param[in] ops What to do in each direction
  //! \param[in] rational Carry the weights of \a surf into the new basis
  static Go::SplineSurface* adjustBasis(const Go::SplineSurface& surf,
                                        const std::array<SplineUtils::AdjustOp,2>& ops,
                                        bool rational = true);
  //! \brief Returns a C^p-1 basis of one degree higher than \a *svol.
  //! \param[in] svol The basis to adjust
  //! \param[in] ops What to do in each direction
  //! \param[in] rational Carry the weights of \a svol into the new basis
  static Go::SplineVolume* adjustBasis(const Go::SplineVolume& svol,
                                       const std::array<SplineUtils::AdjustOp,3>& ops,
                                       bool rational = true);

  //! \brief Returns \e true if Greville interpolation can't be used.
  bool noGreville() const
  {
    switch (myType) {
    case REDUCED_CONT_RAISE_BASIS1:
    case REDUCED_CONT_RAISE_BASIS2:
    case CURL_COMPATIBLE:
    case DIV_COMPATIBLE:
      return true;
    default:
      return false;
    }
  }

private:
  std::vector<int> MADOF; //!< Matrix of accumulated DOFs for this patch

protected:
  MixedType myType; //!< The type of mixed formulation for this patch
  //! 1-based index of the basis representing the integration elements
  char itgBasis = 2;
  //! If \e true, the last Integrand evaluated was Piola-mapped
  bool piola = false;

  //! Number of basis functions per element in each basis
  std::vector<size_t> elem_size;
  //! Total number of basis functions in each basis
  std::vector<size_t> nb;

  std::vector<unsigned char> nfx; //!< Number of fields on each basis
};

#endif
