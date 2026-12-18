// $Id$
//==============================================================================
//!
//! \file ASMs3Dmx.h
//!
//! \date Dec 28 2010
//!
//! \author Knut Morten Okstad / SINTEF
//!
//! \brief Driver for assembly of structured 3D spline mixed FE models.
//!
//==============================================================================

#ifndef _ASM_S3D_MX_H
#define _ASM_S3D_MX_H

#include "ASMs3D.h"
#include "ASMmxBase.h"
#include <memory>


class MxFiniteElement;


/*!
  \brief Driver for assembly of structured 3D spline mixed FE models.
  \details This class implements a two-field mixed formulation with splines as
  basis functions. The first field is of one order higher than the second field,
  and its basis is obtained by order-elevating the input spline object once.
  By default, the geometry is represented by the second (lower order) basis,
  however, by negating the \a n_f1 argument to the constructor, the first
  basis is used instead.
*/

class ASMs3Dmx : public ASMs3D, private ASMmxBase
{
public:
  //! \brief The constructor initializes the dimension of each basis.
  explicit ASMs3Dmx(const CharVec& n_f);
  //! \brief Copy constructor.
  ASMs3Dmx(const ASMs3Dmx& patch, const CharVec& n_f = CharVec(2,0));
  //! \brief Empty Destructor.
  virtual ~ASMs3Dmx() = default;

  //! \brief Returns the spline volume representing a basis of this patch.
  virtual const Go::SplineVolume* getBasis(int basis = 1) const;
  //! \brief Returns the spline volume representing a basis of this patch.
  virtual Go::SplineVolume* getBasis(int basis = 1);
  //! \brief Returns the spline volume representing the integration basis.
  const Go::SplineVolume* getItgBasis() const;
  //! \brief Returns index of the integration basis for this patch.
  virtual char getIntBasis() const { return itgBasis; }

  //! \brief Returns \e true if the 2ndary solution must be projected.
  virtual bool needsProjection() const { return this->noGreville(); }

  //! \brief Returns the spline surface representing a boundary of this patch.
  //! \param[in] dir Parameter direction defining which boundary to return
  //! \param[in] basis The basis to get the boundary for
  virtual Go::SplineSurface* getBoundary(int dir, int basis = 1);


  // Methods for model generation
  // ============================

  //! \brief Generates the finite element topology data for the patch.
  //! \details The data generated are the element-to-node connectivity array,
  //! the node-to-IJ-index array, as well as global node and element numbers.
  virtual bool generateFEMTopology();

  //! \brief Clears the contents of the patch, making it empty.
  //! \param[in] retainGeometry If \e true, the spline geometry is not cleared.
  //! This is used to reinitialize the patch after it has been refined.
  virtual void clear(bool retainGeometry);

  //! \brief Returns the global coordinates for the given node.
  //! \param[in] inod 1-based node index local to current patch
  virtual Vec3 getCoord(size_t inod) const;

  //! \brief Reads a basis from the given input stream.
  virtual bool readBasis(std::istream& is, size_t basis);

  //! \brief Returns the number of bases.
  virtual size_t getNoBasis() const { return m_basis.size(); }

  //! \brief Returns \e true if a basis is continuous across a patch interface.
  //! \param[in] basis 1-based basis index
  virtual bool isContinuousBasis(size_t basis) const
  { return this->continuousBasis(basis,nsd); }

  //! \brief Returns \e true if a mixed basis is continuous over a boundary.
  //! \param[in] lIndex Local index of the boundary edge or face
  //! \param[in] basis 1-based basis index
  virtual bool isContinuousOverBoundary(int lIndex, size_t basis) const
  { return this->continuousOverBoundary(lIndex,basis,nsd); }

  //! \brief Flags whether the integrand maps this patch with the Piola transform.
  virtual void setPiolaMapped(bool mapped) { piola = mapped; }

  //! \brief Returns \e true if the DOFs of a basis follow the parametrization.
  //! \param[in] basis 1-based basis index
  virtual bool dofsFollowParametrization(size_t basis) const
  { return piola && this->compatibleSpace() && basis <= nsd; }

  //! \brief Returns the total number of nodes in this patch.
  virtual size_t getNoNodes(int basis) const;
  //! \brief Returns the number of solution fields.
  virtual unsigned char getNoFields(int basis) const;
  //! \brief Returns the number of DOFs per node.
  //! \param[in] inod 1-based node index local to current patch
  virtual unsigned char getNodalDOFs(size_t inod) const;
  //! \brief Returns the classification of a node.
  //! \param[in] inod 1-based node index local to current patch
  virtual char getNodeType(size_t inod) const;

  //! \brief Initializes the patch level MADOF array for mixed problems.
  virtual void initMADOF(const int* sysMadof);

  //! \brief Connects all matching nodes on two adjacent boundary faces.
  //! \param[in] face Local face index of this patch, in range [1,6]
  //! \param neighbor The neighbor patch
  //! \param[in] nface Local face index of neighbor patch, in range [1,6]
  //! \param[in] norient Relative face orientation flag (see class ASMs3D)
  //! \param[in] basis Which basis to connect, or 0 for all.
  //! \param[in] coordCheck False to disable coordinate checks (periodic connections)
  //! \param[in] thick Thickness of connection
  virtual bool connectPatch(int face, ASM3D& neighbor, int nface, int norient,
                            int basis, bool coordCheck, int thick);

  //! \brief Makes two opposite boundary faces periodic.
  //! \param[in] dir Parameter direction defining the periodic faces
  virtual void closeBoundaries(int dir, int, int);


  // Methods for integration of finite element quantities.
  // These are the main computational methods of the ASM class hierarchy.
  // ====================================================================

  //! \brief Evaluates an integral over the interior patch domain.
  //! \param integrand Object with problem-specific data and methods
  //! \param glbInt The integrated quantity
  //! \param[in] time Parameters for nonlinear/time-dependent simulations
  virtual bool integrate(Integrand& integrand,
                         GlobalIntegral& glbInt, const TimeDomain& time);

  //! \brief Evaluates a boundary integral over a patch edge.
  //! \param integrand Object with problem-specific data and methods
  //! \param[in] lIndex Local index of the boundary edge
  //! \param glbInt The integrated quantity
  //! \param[in] time Parameters for nonlinear/time-dependent simulations
  virtual bool integrate(Integrand& integrand, int lIndex,
                         GlobalIntegral& glbInt, const TimeDomain& time);

  //! \brief Evaluates an integral over element interfaces in the patch.
  //! \param integrand Object with problem-specific data and methods
  //! \param glbInt The integrated quantity
  //! \param[in] time Parameters for nonlinear/time-dependent simulations
  //! \param[in] iChk Object checking if an element interface has contributions
  virtual bool integrate(Integrand& integrand, GlobalIntegral& glbInt,
                         const TimeDomain& time, const ASM::InterfaceChecker& iChk);

  //! \brief Evaluates the bases at a point on the boundary of an element.
  //! \param[in] iel 1-based element index local to current patch
  //! \param[in] lIndex Local index of the boundary face/edge
  //! \param[in] s Parametric coordinates of the point in first direction
  //! \param[in] t Parametric coordinates of the point in second direction
  //! \param fe Element data to fill, sized for one element of this patch
  //! \param[out] Xnod Nodal coordinates of the element
  //! \param[out] Jac Inverse of the Jacobian of the coordinate mapping
  //! \param[out] normal Outward unit normal of the boundary at the point
  //! \param[out] X Cartesian coordinates of the point
  //! \param[in] piola Which Piola mapping to compute as well, as the
  //! contravariant and covariant flags of an integrand type
  virtual double evalBoundaryPoint(int iel, short int lIndex,
                                   double s, double t,
                                   MxFiniteElement& fe, Matrix& Xnod,
                                   Matrix& Jac, Vec3& normal, Vec3& X,
                                   int piola) const;

  //! \brief Returns the number of nodes of an element, basis by basis.
  virtual std::vector<size_t> getElementSizes(int) const { return elem_size; }

  //! \brief Fits a Dirichlet condition on a Piola mapped basis on a face.
  //! \param[in] dface The boundary face to fit over
  //! \param[in] sf Prescribed normal velocity, if given as a scalar function
  //! \param[in] vf Prescribed vector field, if given as a vector function
  //! \param[in] time Current time
  //! \param[in] tangent If \e true, use time-derivatives of prescribed values
  //! \return Spline surface with the resulting control point values
  virtual Go::SplineSurface* projectPiolaDirichlet(const DirichletFace& dface,
                                                   const RealFunc* sf,
                                                   const VecFunc* vf,
                                                   double time,
                                                   bool tangent) const;

  // Post-processing methods
  // =======================

  //! \brief Evaluates the geometry at a specified point.
  //! \param[in] xi Dimensionless parameters in range [0.0,1.0] of the point
  //! \param[out] param The (u,v,w) parameters of the point in knot-span domain
  //! \param[out] X The Cartesian coordinates of the point
  //! \return Local node number within the patch that matches the point, if any
  //! \return 0 if no node (control point) matches this point
  virtual int evalPoint(const double* xi, double* param, Vec3& X) const;

  //! \brief Extract the primary solution field at the specified nodes.
  //! \param[out] sField Solution field
  //! \param[in] locSol Solution vector local to current patch
  //! \param[in] nodes 1-based local node numbers to extract solution for
  virtual bool getSolution(Matrix& sField, const Vector& locSol,
                           const IntVec& nodes) const;

  using ASMs3D::evalSolution;
  //! \brief Evaluates the primary solution field at the given points.
  //! \param[out] sField Solution field
  //! \param[in] locSol Solution vector local to current patch
  //! \param[in] gpar Parameter values of the result sampling points
  //! \param[in] regular Flag indicating how the sampling points are defined
  //! \param[in] deriv Derivative order to return
  //! \param[in] nf If non-zero evaluates nf fields on first basis
  //!
  //! \details When \a regular is \e true, it is assumed that the parameter
  //! value array \a gpar forms a regular tensor-product point grid of dimension
  //! \a gpar[0].size() \a X \a gpar[1].size() \a X \a gpar[2].size().
  //! Otherwise, we assume that it contains the \a u, \a v and \a w parameters
  //! directly for each sampling point.
  virtual bool evalSolution(Matrix& sField, const Vector& locSol,
                            const RealArray* gpar, bool regular,
                            int deriv, int nf) const;

  //! \brief Evaluates the primary solution field with the Piola mapping.
  //! \param[out] sField Solution field
  //! \param[in] locSol Solution vector local to current patch
  //! \param[in] gpar Parameter values of the result sampling points
  //! \param[in] regular Flag indicating how the sampling points are defined
  //! \param[in] includeUnmapped If \e true, include non-Piola mapped fields
  //!
  //! \details When \a regular is \e true, it is assumed that the parameter
  //! value array \a gpar forms a regular tensor-product point grid of dimension
  //! \a gpar[0].size() \a X \a gpar[1].size() \a X \a gpar[2].size().
  //! Otherwise, we assume that it contains the \a u, \a v and \a w parameters
  //! directly for each sampling point.
  virtual bool evalSolutionPiola(Matrix& sField, const Vector& locSol,
                                 const RealArray* gpar, bool regular,
                                 bool includeUnmapped) const;

  //! \brief Evaluates the secondary solution field at the given points.
  //! \param[out] sField Solution field
  //! \param[in] integrand Object with problem-specific data and methods
  //! \param[in] gpar Parameter values of the result sampling points
  //! \param[in] regular Flag indicating how the sampling points are defined
  //!
  //! \details The secondary solution is derived from the primary solution,
  //! which is assumed to be stored within the \a integrand for current patch.
  //! When \a regular is \e true, it is assumed that the parameter value array
  //! \a gpar forms a regular tensor-product point grid of dimension
  //! \a gpar[0].size() \a X \a gpar[1].size() \a X \a gpar[2].size().
  //! Otherwise, we assume that it contains the \a u, \a v and \a w parameters
  //! directly for each sampling point.
  virtual bool evalSolution(Matrix& sField, const IntegrandBase& integrand,
                            const RealArray* gpar, bool regular) const;

  //! \brief Checks if a separate projection basis is used for this patch.
  virtual bool separateProjectionBasis() const;

  //! \brief Extracts nodal results for this patch from the global vector.
  //! \param[in] globVec Global solution vector in DOF-order
  //! \param[out] nodeVec Nodal result vector for this patch
  //! \param[in] basis Which basis (or 0 for both) to extract nodal values for
  virtual void extractNodeVec(const RealArray& globVec, RealArray& nodeVec,
                              unsigned char, int basis) const;

  //! \brief Injects nodal results for this patch into a global vector.
  //! \param[in] nodeVec Nodal result vector for this patch
  //! \param[out] globVec Global solution vector in DOF-order
  //! \param[in] basis Which basis (or 0 for both) to extract nodal values for
  virtual bool injectNodeVec(const RealArray& nodeVec, RealArray& globVec,
                             unsigned char, int basis) const;

  //! \brief Generates element groups for multi-threading of interior integrals.
  //! \param[in] integrand Object with problem-specific data and methods
  //! \param[in] silence If \e true, suppress threading group outprint
  //! \param[in] ignoreGlobalLM If \e true ignore global multipliers in sanity check
  virtual void generateThreadGroups(const Integrand& integrand, bool silence,
                                    bool ignoreGlobalLM);

  //! \brief Generates element groups for multi-threading of boundary integrals.
  //! \param[in] lIndex Local index [1,6] of the boundary face
  //! \param[in] silence If \e true, suppress threading group outprint
  virtual void generateThreadGroups(char lIndex, bool silence, bool);

  //! \brief Returns the number of nodal points in each parameter direction.
  //! \param[out] n1 Number of nodes in first (u) direction
  //! \param[out] n2 Number of nodes in second (v) direction
  //! \param[out] n3 Number of nodes in third (w) direction
  //! \param[in] basis Which basis to return size parameters for
  virtual bool getSize(int& n1, int& n2, int& n3, int basis) const;

  //! \brief Returns true if the last passed integrand used Piola mapping.
  bool usePiola() const { return piola; }

protected:
  //! \brief Returns 0-based index of first node on integration basis.
  virtual int getFirstItgElmNode() const;
  //! \brief Returns 0-based index of last node on integration basis.
  virtual int getLastItgElmNode() const;

  //! \brief Finds the global (or patch-local) node numbers on a patch boundary.
  //! \param[in] lIndex Local index of the boundary edge
  //! \param nodes Array of node numbers
  //! \param[in] basis Which basis to grab nodes for (0 for all)
  //! \param[in] thick Thickness of connection
  //! \param[in] local If \e true return patch-local node numbers
  virtual void getBoundaryNodes(int lIndex, IntVec& nodes, int basis,
                                int thick, int, bool local) const;

  //! \brief Returns the maximum spline orders for thread groups calculations.
  std::array<int,3> getMaxSplineOrder() const;

  std::vector<std::shared_ptr<Go::SplineVolume>> m_basis; //!< Vector of bases
};

#endif
