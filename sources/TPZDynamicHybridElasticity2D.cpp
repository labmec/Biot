#include "TPZDynamicHybridElasticity2D.h"
    
    
TPZDynamicHybridElasticity2D::TPZDynamicHybridElasticity2D(int id, STATE E, STATE nu, STATE rho, STATE fx, STATE fy, STATE pp, int planestress) :
                            TPZHybridElasticity2D(id,E,nu,fx,fy,pp,planestress) 
{
    fDensity = rho;
}

void TPZDynamicHybridElasticity2D::Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    switch (fAssemblyMode) {
        case AssemblyMode::EStiff:
            TPZHybridElasticity2D::Contribute(datavec, weight, ek, ef);
            return;
        case AssemblyMode::EMass:
            ContributeMass(datavec, weight, ek);
            return;
        case AssemblyMode::EEffective:
            ContributeEffective(datavec, weight, ek, ef);
            return;
        case AssemblyMode::EInitialAcceleration:
        case AssemblyMode::EProjection:
            ContributeConstrainedMass(datavec, weight, ek, ef);
            return;
    }
    DebugStop();
}

void TPZDynamicHybridElasticity2D::ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek,TPZFMatrix<STATE> &ef,TPZBndCondT<STATE> &bc)
{
    switch (fAssemblyMode) {
        case AssemblyMode::EStiff:
        case AssemblyMode::EEffective: // same boundary terms as the static problem, evaluated at the current time
            TPZHybridElasticity2D::ContributeBC(datavec, weight, ek, ef, bc);
            return;
        case AssemblyMode::EMass:
            return;
        case AssemblyMode::EInitialAcceleration:
        case AssemblyMode::EProjection:
            ContributeBCConstrainedMass(datavec, weight, ek, ef, bc);
            return;
    }
    DebugStop();
}

void TPZDynamicHybridElasticity2D::FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const
{
    TPZMatCombinedSpacesT<STATE>::FillDataRequirements(datavec);
    if (fAssemblyMode == AssemblyMode::EEffective || fAssemblyMode == AssemblyMode::EInitialAcceleration) {
        if (datavec.size() < 2) DebugStop();
        datavec[1].fNeedsSol = true; // u_pred (EEffective) or u0 and its gradient (EInitialAcceleration)
    }
}

void TPZDynamicHybridElasticity2D::AddMassMatrix(const TPZFMatrix<REAL> &phi, STATE factor, TPZFMatrix<STATE> &ek) const
{
    const int64_t nshape = phi.Rows();
    for (int64_t i = 0; i < nshape; i++) {
        for (int64_t j = 0; j < nshape; j++) {
            const STATE val = factor * phi(i, 0) * phi(j, 0);
            for (int s = 0; s < fNState; s++) {
                ek(fNState * i + s, fNState * j + s) += val;
            }
        }
    }
}

void TPZDynamicHybridElasticity2D::ContributeEffective(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                                       TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    if (fEffectiveMassFactor <= 0.) DebugStop(); // c0 = 1/(beta dt^2) not set

    // K + rigid-body coupling | f + prestress
    TPZHybridElasticity2D::Contribute(datavec, weight, ek, ef);

    // + c0 M | + c0 M u_pred
    const TPZFMatrix<REAL> &phi = datavec[1].phi;
    const int64_t nshape = phi.Rows();
    const STATE factor = weight * fDensity * fEffectiveMassFactor;
    AddMassMatrix(phi, factor, ek);

    const auto &uPred = datavec[1].sol[0];
    if (uPred.size() < fNState) DebugStop();
    for (int64_t i = 0; i < nshape; i++) {
        for (int s = 0; s < fNState; s++) {
            ef(fNState * i + s, 0) += factor * uPred[s] * phi(i, 0);
        }
    }
}

void TPZDynamicHybridElasticity2D::ContributeConstrainedMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                                             TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    const TPZFMatrix<REAL> &phi = datavec[1].phi;
    const int64_t nshape = phi.Rows();
    const int64_t nDispEqs = fNState * nshape;

    // Base contribution (K + rigid-body coupling | f + prestress) in temporaries: keeps the coupling
    // terms written by TPZHybridElasticity2D::Contribute, but not the stiffness (displacement-displacement) block
    TPZFMatrix<STATE> ekBase(ek.Rows(), ek.Cols(), 0.), efBase(ef.Rows(), ef.Cols(), 0.);
    TPZHybridElasticity2D::Contribute(datavec, weight, ekBase, efBase);
    for (int64_t i = 0; i < ek.Rows(); i++) {
        for (int64_t j = 0; j < ek.Cols(); j++) {
            if (i < nDispEqs && j < nDispEqs) continue;
            ek(i, j) += ekBase(i, j);
        }
    }

    // + M
    AddMassMatrix(phi, weight * fDensity, ek);

    if (fAssemblyMode == AssemblyMode::EInitialAcceleration) {
        // rhs = f + prestress - K u0, with K u0 = B^T D (B u0) using the same B as TPZHybridElasticity2D::Contribute
        for (int64_t i = 0; i < ef.Rows(); i++) ef(i, 0) += efBase(i, 0);

        TPZFMatrix<REAL> dphixyz(Dimension(), nshape);
        TPZAxesTools<REAL>::Axes2XYZ(datavec[1].dphix, dphixyz, datavec[1].axes);

        const auto &dudaxes = datavec[1].dsol[0];
        TPZFNMatrix<6, STATE> dudx(3, dudaxes.Cols());
        TPZAxesTools<STATE>::Axes2XYZ(dudaxes, dudx, datavec[1].axes); // dudx(i,k) = d u_k / d x_i

        TPZFNMatrix<3, STATE> strain(3, 1, 0.), stress(3, 1, 0.);
        strain(0, 0) = dudx(0, 0);                 // du_x/dx
        strain(1, 0) = dudx(1, 1);                 // du_y/dy
        strain(2, 0) = dudx(1, 0) + dudx(0, 1);    // du_x/dy + du_y/dx (as row 2 of B)

        TPZFNMatrix<9, STATE> D(3, 3, 0.);
        ComputeD(datavec[0].x, D);
        D.Multiply(strain, stress);

        for (int64_t in = 0; in < nshape; in++) {
            ef(2 * in, 0)     -= weight * (dphixyz(0, in) * stress(0, 0) + dphixyz(1, in) * stress(2, 0));
            ef(2 * in + 1, 0) -= weight * (dphixyz(1, in) * stress(1, 0) + dphixyz(0, in) * stress(2, 0));
        }
    }
    else if (fAssemblyMode == AssemblyMode::EProjection) {
        // rhs = M w (rho-weighted projection of w)
        if (!fProjectionFunction) DebugStop();
        TPZManVector<STATE, 3> w(3, 0.);
        fProjectionFunction(datavec[1].x, w);
        const STATE factor = weight * fDensity;
        for (int64_t i = 0; i < nshape; i++) {
            for (int s = 0; s < fNState; s++) {
                ef(fNState * i + s, 0) += factor * w[s] * phi(i, 0);
            }
        }
    }
    else {
        DebugStop();
    }
}

void TPZDynamicHybridElasticity2D::ContributeBCConstrainedMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                                                               TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc)
{
    // Mixed (spring) conditions would need u0 on the boundary: not supported in these modes
    if (bc.Type() != 0 && bc.Type() != 1) DebugStop();
    const bool dirichlet = (bc.Type() == 0);

    // Penalty terms (ek) are always kept: they are constraints. The rhs (ef) is kept or dropped:
    //  EInitialAcceleration: Neumann traction t(0) kept (hybrid: lambda0 = t(0)); Dirichlet value -> g''(0) = 0
    //  EProjection         : Dirichlet value kept for displacements (g(0)), zero for velocities (g'(0) = 0);
    //                        Neumann dropped (primal: no load; hybrid: lambda penalised to 0)
    bool keepRhs = false;
    if (fAssemblyMode == AssemblyMode::EInitialAcceleration) {
        if (dirichlet && bc.HasForcingFunctionBC()) DebugStop(); // time-dependent Dirichlet: g''(0) not available
        keepRhs = !dirichlet;
    }
    else if (fAssemblyMode == AssemblyMode::EProjection) {
        if (dirichlet && bc.HasForcingFunctionBC() && fProjectionTarget == ProjectionTarget::EVelocity) DebugStop(); // g'(0) not available
        keepRhs = dirichlet && fProjectionTarget == ProjectionTarget::EDisplacement;
    }
    else {
        DebugStop();
    }

    TPZFMatrix<STATE> ekBase(ek.Rows(), ek.Cols(), 0.), efBase(ef.Rows(), ef.Cols(), 0.);
    TPZHybridElasticity2D::ContributeBC(datavec, weight, ekBase, efBase, bc);
    ek += ekBase;
    if (keepRhs) ef += efBase;
}

void TPZDynamicHybridElasticity2D::ContributeMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec,  REAL weight, TPZFMatrix<STATE> &ek){
    
    TPZFMatrix<REAL> &phi = datavec[1].phi;
    int64_t nshape = phi.Rows();
    TPZFNMatrix<400,STATE> phivec(nshape*fNState, fNState, 0.0);


    for (int i = 0; i < nshape; i++) {
        for (int s = 0; s < fNState; s++) {
            phivec(fNState * i + s, s) = phi(i, 0);
        }
    }

    REAL factor = weight * fDensity;
    ek.AddContribution(0, 0, phivec, 0, phivec, 1, factor);
}