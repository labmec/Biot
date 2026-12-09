#ifndef TPZDYNAMICHYBRIDELASTICITY2D_H
#define TPZDYNAMICHYBRIDELASTICITY2D_H

#include "Elasticity/TPZHybridElasticity2D.h"
#include "TPZMatBase.h"
#include "TPZMatCombinedSpaces.h"
#include "pzaxestools.h"
#include "TPZMaterialDataT.h"
#include <functional>

class TPZDynamicHybridElasticity2D : public TPZHybridElasticity2D{
public:

    /** Assembly modes (u: displacement, g: distributed multiplier, r: rigid-body averages):
     *  EStiff               : K + rigid-body coupling | f + prestress                    (static / full-system Newmark)
     *  EMass                : M only (no coupling)    | nothing                          (full-system Newmark only)
     *  EEffective           : K + coupling + c0 M     | f + prestress + c0 M u_pred      (condensed Newmark step, c0 = 1/(beta dt^2))
     *  EInitialAcceleration : M + coupling (no K)     | f + prestress - K u0             (a0 and the physical lambda0)
     *  EProjection          : M + coupling (no K)     | M w, w = projection function     (initial u0 / v0 from a function)
     *  EEffective and EInitialAcceleration read u_pred / u0 from the solution of the displacement mesh (datavec[1]). */
    enum class AssemblyMode {EStiff, EMass, EEffective, EInitialAcceleration, EProjection};

    // Quantity projected in EProjection: sets the Dirichlet values used (g(0) for EDisplacement, 0 for EVelocity)
    enum class ProjectionTarget {EDisplacement, EVelocity};

    using ProjectionFunction = std::function<void(const TPZVec<REAL> &x, TPZVec<STATE> &w)>;

    TPZDynamicHybridElasticity2D(int id, STATE E, STATE nu, STATE rho, STATE fx, STATE fy, STATE pp, int planestress = 1);

    virtual void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec,
                    REAL weight,
                    TPZFMatrix<STATE> &ek,
                    TPZFMatrix<STATE> &ef) override;

    virtual void ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec,
                              REAL weight, TPZFMatrix<STATE> &ek,
                              TPZFMatrix<STATE> &ef,
                              TPZBndCondT<STATE> &bc) override;

    TPZMaterial *NewMaterial() const override {
        return new TPZDynamicHybridElasticity2D(*this);
    }

    void SetAssemblyMode(AssemblyMode mode) {
        fAssemblyMode = mode;

    }

    AssemblyMode GetAssemblyMode() const { return fAssemblyMode; }

    // Factor multiplying the mass matrix in EEffective mode: c0 = 1/(beta dt^2)
    void SetEffectiveMassFactor(STATE c0) { fEffectiveMassFactor = c0; }

    STATE EffectiveMassFactor() const { return fEffectiveMassFactor; }

    // Function w(x) projected in EProjection mode and the quantity it represents
    void SetProjectionFunction(ProjectionFunction w, ProjectionTarget target) {
        fProjectionFunction = w;
        fProjectionTarget = target;
    }

    // Requests the displacement solution at the integration points in EEffective and EInitialAcceleration modes
    void FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const override;

private:

    void ContributeMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec,
                        REAL weight,
                        TPZFMatrix<STATE> &ek);

    // Adds factor * (phi_i phi_j) to the displacement-displacement block of ek
    void AddMassMatrix(const TPZFMatrix<REAL> &phi, STATE factor, TPZFMatrix<STATE> &ek) const;

    // EEffective: K + rigid-body coupling + c0 M | f + prestress + c0 M u_pred
    void ContributeEffective(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                             TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef);

    // EInitialAcceleration and EProjection: M + rigid-body coupling (no K) | mode-dependent rhs
    void ContributeConstrainedMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                   TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef);

    // Boundary conditions for EInitialAcceleration and EProjection (penalties kept, rhs kept or dropped by BC type)
    void ContributeBCConstrainedMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                     TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc);

    AssemblyMode fAssemblyMode = AssemblyMode::EStiff;

    STATE fEffectiveMassFactor = 0.0;

    ProjectionFunction fProjectionFunction;

    ProjectionTarget fProjectionTarget = ProjectionTarget::EDisplacement;

    STATE fDensity = 1.0;

    int fNState = 2; //2D
};


#endif
