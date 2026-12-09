#include "TPZDynamicElasticity.h"
#include <cmath>

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::Contribute(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    switch (fAssemblyMode) {
        case AssemblyMode::EStiff:
            TElasticity::Contribute(data, weight, ek, ef);
            return;
        case AssemblyMode::EMass:
            ContributeMass(data, weight, ek);
            return;
        case AssemblyMode::EProjection:
            ContributeProjection(data, weight, ek, ef);
            return;
    }
    DebugStop();
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::ContributeBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc)
{
    switch (fAssemblyMode) {
        case AssemblyMode::EStiff:
            TElasticity::ContributeBC(data, weight, ek, ef, bc);
            return;
        case AssemblyMode::EMass:
            if (fUseMassBCPenalty) {
                ContributeMassBC(data, weight, ek, ef, bc);
            }
            return;
        case AssemblyMode::EProjection:
            ContributeProjectionBC(data, weight, ek, ef, bc);
            return;
    }
    DebugStop();
}

template<class TElasticity>
STATE TPZDynamicElasticity<TElasticity>::MassDensity() const
{
    STATE massDensity = fDensity;
    if constexpr (std::is_same_v<TElasticity, TPZElasticity1D>) {
        // The 1D mass per unit length is rho*A. fSection is read here, at assembly time,
        // so a section changed later through SetElasticity() is still used.
        massDensity *= this->fSection;
    }
    return massDensity;
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::AddConsistentMass(const TPZFMatrix<REAL> &phi, STATE factor, TPZFMatrix<STATE> &ek) const
{
    // factor * Phi Phi^T, with Phi the (nshape*nstate x nstate) vector shape matrix
    const int64_t nshape = phi.Rows();
    const int nstate = this->NStateVariables();
    TPZFNMatrix<400,STATE> phivec(nshape*nstate, nstate, 0.0);
    for (int64_t i = 0; i < nshape; i++) {
        for (int s = 0; s < nstate; s++) {
            phivec(nstate*i + s, s) = phi(i, 0);
        }
    }
    ek.AddContribution(0, 0, phivec, 0, phivec, 1, factor);
}

template<class TElasticity>
bool TPZDynamicElasticity<TElasticity>::AddDirichletPenalty(const TPZFMatrix<REAL> &phi, REAL weight, TPZBndCondT<STATE> &bc, TPZFMatrix<STATE> &ek) const
{
    // Only the BC types that the static material enforces by penalty are constraints:
    // 0 (Dirichlet, all components) and, in 2D, 3 (directional null Dirichlet).
    constexpr bool is2D = std::is_same_v<TElasticity, TPZElasticity2D>;
    const int bcType = bc.Type();
    if (bcType != 0 && !(is2D && bcType == 3)) return false;

    const int64_t nshape = phi.Rows();
    const int nstate = this->NStateVariables();
    const STATE bigNumber = TPZMaterial::fBigNumber;

    if (bcType == 0) {
        for (int64_t i = 0; i < nshape; i++) {
            for (int64_t j = 0; j < nshape; j++) {
                const STATE penalty = bigNumber * phi(i, 0)*phi(j, 0) * weight;
                for (int s = 0; s < nstate; s++) {
                    ek(nstate*i + s, nstate*j + s) += penalty;
                }
            }
        }
        return true;
    }

    // Type 3: same penalty matrix as TPZElasticity2D::ContributeBC (Val2 holds the constrained direction)
    const auto &dir = bc.Val2();
    for (int64_t i = 0; i < nshape; i++) {
        for (int64_t j = 0; j < nshape; j++) {
            const STATE penalty = bigNumber * phi(i, 0)*phi(j, 0) * weight;
            for (int a = 0; a < nstate; a++) {
                for (int b = 0; b < nstate; b++) {
                    ek(nstate*i + a, nstate*j + b) += penalty * dir[a] * dir[b];
                }
            }
        }
    }
    return true;
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::ContributeMass(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek)
{
    const auto &phi = data.phi;
    const int64_t nshape = phi.Rows();
    const int nstate = this->NStateVariables();
    const STATE massDensity = MassDensity();

    if (fLumpedMass) {
        // Row-sum lumping: M_ii = sum_j int rho phi_i phi_j = int rho phi_i (sum_j phi_j).
        // It is a meaningful lumped mass only if the shape functions are a partition of unity,
        // which holds for linear elements but not for the hierarchical NeoPZ functions of higher order.
        STATE sumPhi = 0.;
        for (int64_t j = 0; j < nshape; j++) sumPhi += phi(j, 0);
        if (std::abs(sumPhi - 1.) > 1.e-10) {
            PZError << __PRETTY_FUNCTION__
                    << ": lumped mass requires shape functions that sum to 1 (pOrder = 1); sum = "
                    << sumPhi << "\n";
            DebugStop();
        }
        for (int64_t i = 0; i < nshape; i++) {
            const STATE mii = weight * massDensity * phi(i, 0) * sumPhi;
            for (int s = 0; s < nstate; s++) {
                ek(nstate*i + s, nstate*i + s) += mii;
            }
        }
        return;
    }

    AddConsistentMass(phi, weight*massDensity, ek);
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::ContributeMassBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc)
{
    // The acceleration rhs is a_D = 0. This holds only for a prescribed displacement that is
    // constant in time. A time-dependent Dirichlet value (forcing function) would need
    // a_D = d2u_D/dt2(0), which this material does not know.
    if (bc.Type() == 0 && bc.HasForcingFunctionBC()) {
        PZError << __PRETTY_FUNCTION__
                << ": mass BC penalty with a time-dependent Dirichlet value (matId " << bc.Id()
                << ") is not supported: the initial acceleration would be wrong.\n";
        DebugStop();
    }

    // Penalty only: the constrained accelerations are zero, so ef gets no contribution
    AddDirichletPenalty(data.phi, weight, bc, ek);
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::ContributeProjection(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    if (!fProjectionFunction) {
        PZError << __PRETTY_FUNCTION__ << ": EProjection mode without a projection function\n";
        DebugStop();
    }

    const auto &phi = data.phi;
    const int64_t nshape = phi.Rows();
    const int nstate = this->NStateVariables();
    const STATE massDensity = MassDensity();

    // Always the consistent mass: a projection with the lumped matrix would not be an L2 projection
    AddConsistentMass(phi, weight*massDensity, ek);

    // rhs: int rho w phi_i (rho*A in 1D). It is integrated with the element rule (order 2p), which is
    // not exact for a non-polynomial w: see DynamicSimulation::ProjectFunctionH1.
    TPZManVector<STATE, 3> w(3, 0.);
    fProjectionFunction(data.x, w);
    const STATE factor = weight * massDensity;
    for (int64_t i = 0; i < nshape; i++) {
        for (int s = 0; s < nstate; s++) {
            ef(nstate*i + s, 0) += factor * w[s] * phi(i, 0);
        }
    }
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::ContributeProjectionBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc)
{
    // Neumann and mixed conditions do not constrain the projection
    const auto &phi = data.phi;
    if (!AddDirichletPenalty(phi, weight, bc, ek)) return;

    // Type 3 is a null displacement (and velocity): no rhs.
    // Type 0: rhs = BIG * value, with value = u_D(0) for a displacement and 0 for a velocity.
    if (bc.Type() != 0) return;

    if (fProjectionTarget == ProjectionTarget::EVelocity) {
        if (bc.HasForcingFunctionBC()) {
            // A time-dependent Dirichlet value would need du_D/dt(0), which this material does not know
            PZError << __PRETTY_FUNCTION__
                    << ": velocity projection with a time-dependent Dirichlet value (matId " << bc.Id()
                    << ") is not supported.\n";
            DebugStop();
        }
        return;
    }

    const int nstate = this->NStateVariables();
    TPZManVector<STATE, 3> uD(nstate, 0.);
    if (bc.HasForcingFunctionBC()) {
        // Value at the time held by the caller (t = 0 for an initial condition)
        TPZFNMatrix<9, STATE> dummy(nstate, nstate, 0.);
        bc.ForcingFunctionBC()(data.x, uD, dummy);
    }
    else {
        for (int s = 0; s < nstate; s++) uD[s] = bc.Val2()[s];
    }

    const int64_t nshape = phi.Rows();
    const STATE bigNumber = TPZMaterial::fBigNumber;
    for (int64_t i = 0; i < nshape; i++) {
        for (int s = 0; s < nstate; s++) {
            ef(nstate*i + s, 0) += bigNumber * uD[s] * phi(i, 0) * weight;
        }
    }
}

template<class TElasticity>
int TPZDynamicElasticity<TElasticity>::ClassId() const
{
    if constexpr (std::is_same_v<TElasticity, TPZElasticity1D>) {
        return Hash("TPZDynamicElasticity1D") ^ TElasticity::ClassId() << 1;
    }
    else {
        return Hash("TPZDynamicElasticity2D") ^ TElasticity::ClassId() << 1;
    }
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::Write(TPZStream &buf, int withclassid) const
{
    TElasticity::Write(buf, withclassid);
    buf.Write(&fDensity, 1);
    const int mode = static_cast<int>(fAssemblyMode);
    buf.Write(&mode, 1);
    const int usePenalty = fUseMassBCPenalty ? 1 : 0;
    buf.Write(&usePenalty, 1);
    const int lumped = fLumpedMass ? 1 : 0;
    buf.Write(&lumped, 1);
}

template<class TElasticity>
void TPZDynamicElasticity<TElasticity>::Read(TPZStream &buf, void *context)
{
    TElasticity::Read(buf, context);
    buf.Read(&fDensity, 1);
    int mode = 0;
    buf.Read(&mode, 1);
    // EProjection is not a stored state: its function cannot be saved
    if (mode != static_cast<int>(AssemblyMode::EStiff) && mode != static_cast<int>(AssemblyMode::EMass)) {
        DebugStop();
    }
    fAssemblyMode = static_cast<AssemblyMode>(mode);
    int usePenalty = 0;
    buf.Read(&usePenalty, 1);
    fUseMassBCPenalty = (usePenalty != 0);
    int lumped = 0;
    buf.Read(&lumped, 1);
    fLumpedMass = (lumped != 0);
}

template class TPZDynamicElasticity<TPZElasticity1D>;
template class TPZDynamicElasticity<TPZElasticity2D>;
