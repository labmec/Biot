#ifndef TPZDYNAMICELASTICITY_H
#define TPZDYNAMICELASTICITY_H

#include "Elasticity/TPZElasticity2D.h"
#include "TPZElasticity1D.h"
#include <functional>
#include <type_traits>

/**
 * @brief Quantity that a projected function represents. It sets the Dirichlet value of the projection:
 * the prescribed displacement u_D(0) for EDisplacement, 0 for EVelocity (constant Dirichlet values only).
 * Declared outside the template so the 1D and 2D materials share one type.
 */
enum class ProjectionTarget {EDisplacement, EVelocity};

/**
 * @brief Elastodynamics wrapper around a static H1 elasticity material (1D bar or 2D).
 *
 * Assembly modes:
 *  EStiff      : stiffness system of the static base (K | f + prestress, with its boundary conditions)
 *  EMass       : mass matrix M (consistent, or row-sum lumped with SetLumpedMass(true), linear elements only)
 *  EProjection : rho-weighted L2 projection of a function w (initial u0 or v0):
 *                consistent M | int rho w phi, with the Dirichlet values held by penalty
 *                (u_D(0) for a displacement, 0 for a velocity)
 */
template<class TElasticity>
class TPZDynamicElasticity : public TElasticity{

    static_assert(std::is_same_v<TElasticity, TPZElasticity1D> || std::is_same_v<TElasticity, TPZElasticity2D>,
                  "TPZDynamicElasticity is only implemented for TPZElasticity1D and TPZElasticity2D");

public:

    enum class AssemblyMode {EStiff, EMass, EProjection};

    // w(x): fills w (one entry per component) at the point x
    using ProjectionFunction = std::function<void(const TPZVec<REAL> &x, TPZVec<STATE> &w)>;

    // Enable this constructor only when the selected static material is exactly TPZElasticity2D
    template<class T = TElasticity, std::enable_if_t<std::is_same_v<T, TPZElasticity2D>, int> = 0>
    TPZDynamicElasticity(int id, STATE E, STATE nu, STATE rho, STATE fx, STATE fy, STATE pp, int planestress = 1)
                        : TElasticity(id, E, nu, fx, fy, pp, planestress), fDensity(rho)
    {
    }

    // Enable this constructor only when the selected static material is exactly TPZElasticity1D
    template<class T = TElasticity, std::enable_if_t<std::is_same_v<T, TPZElasticity1D>, int> = 0>
    TPZDynamicElasticity(int id, STATE E, STATE A, STATE rho, STATE fx = 0.0)
                        : TElasticity(id, E, 0.0, A, fx, 0.0, 0.0), fDensity(rho)
    {
    }

    void Contribute(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) override;

    void ContributeBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc) override;

    TPZMaterial *NewMaterial() const override {
        return new TPZDynamicElasticity(*this);
    }

    int ClassId() const override;

    void Read(TPZStream &buf, void *context) override;

    void Write(TPZStream &buf, int withclassid) const override;

    void SetAssemblyMode(AssemblyMode mode) { fAssemblyMode = mode; }

    AssemblyMode GetAssemblyMode() const { return fAssemblyMode; }

    /** @brief Mass density (per unit volume; in 1D the section area multiplies it) */
    void SetDensity(STATE rho) { fDensity = rho; }

    STATE GetDensity() const { return fDensity; }

    /** @brief rho (2D) or rho*A (1D): the mass per unit of the element measure */
    STATE MassDensity() const;

    /** @brief In EMass mode, add the Dirichlet penalty (BC types 0 and, in 2D, 3) to the mass matrix */
    void SetUseMassBCPenalty(bool enable) { fUseMassBCPenalty = enable; }

    bool GetUseMassBCPenalty() const { return fUseMassBCPenalty; }

    /**
     * @brief Use the row-sum lumped mass instead of the consistent mass.
     * Only valid when the shape functions are a partition of unity (linear elements, pOrder = 1);
     * the NeoPZ hierarchical functions of higher order are not, and ContributeMass stops.
     */
    void SetLumpedMass(bool lumped) { fLumpedMass = lumped; }

    bool GetLumpedMass() const { return fLumpedMass; }

    /** @brief Function w(x) projected in EProjection mode and the quantity it represents */
    void SetProjectionFunction(ProjectionFunction w, ProjectionTarget target) {
        fProjectionFunction = w;
        fProjectionTarget = target;
    }

private:

    // EProjection: consistent mass | int rho w phi (in 1D rho*A)
    void ContributeProjection(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef);

    // EProjection boundary conditions: Dirichlet penalties (types 0 and, in 2D, 3) with the target's rhs
    void ContributeProjectionBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc);

    // Adds factor * Phi Phi^T to ek (consistent mass pattern)
    void AddConsistentMass(const TPZFMatrix<REAL> &phi, STATE factor, TPZFMatrix<STATE> &ek) const;

    // Adds the Dirichlet penalty matrix of BC types 0 and (2D) 3, the same as the static material.
    // Returns false (and adds nothing) for the other types.
    bool AddDirichletPenalty(const TPZFMatrix<REAL> &phi, REAL weight, TPZBndCondT<STATE> &bc, TPZFMatrix<STATE> &ek) const;

    void ContributeMass(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek);

    void ContributeMassBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc);

    AssemblyMode fAssemblyMode = AssemblyMode::EStiff;

    STATE fDensity = 1.0;

    bool fUseMassBCPenalty = false;

    bool fLumpedMass = false;

    // EProjection only; not saved by Write (a projection is a setup step, not a material state)
    ProjectionFunction fProjectionFunction;

    ProjectionTarget fProjectionTarget = ProjectionTarget::EDisplacement;
};

using TPZDynamicElasticity1D = TPZDynamicElasticity<TPZElasticity1D>;
using TPZDynamicElasticity2D = TPZDynamicElasticity<TPZElasticity2D>;

#endif
