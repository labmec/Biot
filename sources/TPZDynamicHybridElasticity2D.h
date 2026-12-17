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
     *  EInitialAcceleration : M + coupling (no K)     | f + prestress - K u0             (a0 and the physical lambda0)
     *  EProjection          : M + coupling (no K)     | M w, w = projection function     (initial u0 / v0 from a function)
     *  EStiffMeanMass       : EStiff + rho G in r-r   | f + prestress                    (condensed RK4: [A B^T; B M])
     *  EMeanProjection      : as EStiffMeanMass       | int rho psi . w in the r rows only (condensed RK4: umean0, vmean0)
     *  EInitialAcceleration reads u0 from the solution of the displacement mesh (datavec[1]).
     *  EStiffMeanMass: G = int psi_i . psi_j, psi = (1,0), (0,1), (-(y-yc), x-xc), is the rigid-body mass. r is not
     *  condensed, so the condensed matrix is K_c + blockdiag(0, M): S(K + E) = S(K) + E when E only touches external
     *  equations.
     *  EMeanProjection: the u and g rows of the rhs are zero, so the condensation passes the r rows through unchanged and
     *  M^-1 (r rows) is the rho-weighted rigid-body projection of w (projection function, see SetProjectionFunction). */
    enum class AssemblyMode {EStiff, EMass, EInitialAcceleration, EProjection, EStiffMeanMass, EMeanProjection};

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

    // Density rho used in the mass matrix
    STATE MassDensity() const { return fDensity; }

    // Function w(x) projected in EProjection mode and the quantity it represents
    void SetProjectionFunction(ProjectionFunction w, ProjectionTarget target) {
        fProjectionFunction = w;
        fProjectionTarget = target;
    }

    // Requests the displacement solution at the integration points in EInitialAcceleration mode
    void FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const override;

private:

    void ContributeMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec,
                        REAL weight,
                        TPZFMatrix<STATE> &ek);

    // EStiffMeanMass: adds rho G (rigid-body mass, same psi and x_c as the coupling of TPZHybridElasticity2D) to the r-r block
    void ContributeMeanMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek) const;

    // EMeanProjection: ek as EStiffMeanMass, ef = int rho psi . w in the r rows only (w = projection function)
    void ContributeMeanProjection(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                  TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef);

    // Adds factor * (phi_i phi_j) to the displacement-displacement block of ek
    void AddMassMatrix(const TPZFMatrix<REAL> &phi, STATE factor, TPZFMatrix<STATE> &ek) const;

    // EInitialAcceleration and EProjection: M + rigid-body coupling (no K) | mode-dependent rhs
    void ContributeConstrainedMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                   TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef);

    // Boundary conditions for EInitialAcceleration and EProjection (penalties kept, rhs kept or dropped by BC type)
    void ContributeBCConstrainedMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                     TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc);

    AssemblyMode fAssemblyMode = AssemblyMode::EStiff;

    ProjectionFunction fProjectionFunction;

    ProjectionTarget fProjectionTarget = ProjectionTarget::EDisplacement;

    STATE fDensity = 1.0;

    int fNState = 2; //2D
};


#endif
