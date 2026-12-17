#ifndef TPZSLIPMATERIAL_H
#define TPZSLIPMATERIAL_H

#include "TPZMatBase.h"
#include "TPZMatCombinedSpaces.h"
#include "pzaxestools.h"
#include "TPZMaterialDataT.h"
#include "TPZFaultStress.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>

/// How the elements of a fault become sliding (FaultData "Activation")
enum class EFaultActivation {
    Criterion,        ///< at each load: element mean of CFF >= 0 (ActivateFailedFaultElements), repeated at the same load
    SuddenWeakening   ///< every element slides from load step 1 on (ApplyFaultCohesion)
};

/// Law of the sliding elements of a fault (FaultData "SlidingLaw"; Formulation-Review.txt 17.8)
enum class ESlidingLaw {
    ResidualStrength, ///< total shear T.t = s tau_r, tau_r = max(c_r - sigma'_n tan(phi_r), 0), normal continuity;
                      ///< penalty [u_t] = K (lambda_t - lambda*_t), lambda*_t = s tau_r - (S0 n).t, from the last solution
    Compliance        ///< [u] = K lambda, K = diag(K_n, K_t) in the (n, t) frame (the earlier law)
};

/**
 * @brief Fault (lambda) material, one per fault. Each element is locked or sliding, by geometric element Id: a locked
 * element contributes nothing (ordinary interface), a sliding one its sliding law (ESlidingLaw).
 */
class TPZSlipMaterial : public TPZMatBase<STATE, TPZMatCombinedSpacesT<STATE>> {
    using TBase = TPZMatBase<STATE, TPZMatCombinedSpacesT<STATE>>;

public:

    TPZSlipMaterial(int matid, int dimension, int nstate) : TPZRegisterClassId(&TPZSlipMaterial::ClassId), TBase(matid) {
        if (dimension < 1 || dimension >3) {
            DebugStop();
        }
        fDim = dimension;
        fNState = nstate;
    }

    /** @brief Default constructor */
    TPZSlipMaterial() : TPZRegisterClassId(&TPZSlipMaterial::ClassId), TBase() {
        fDim = 1;
        fNState = 1;
    }

    [[nodiscard]] int Dimension() const override { return fDim; }

    [[nodiscard]] int NStateVariables() const override { return fNState; }

    std::string Name() const override { return "TPZSlipMaterial"; }

    int VariableIndex(const std::string &name) const override;

    int NSolutionVariables(int var) const override;

    void Solution(const TPZVec<TPZMaterialDataT<STATE>> &datavec, int var, TPZVec<STATE> &solOut) override;

    void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                    TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) override;

    void ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight,
                      TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc) override {}

    int ClassId() const override;

    void Write(TPZStream &buf, int withclassid) const override;

    void Read(TPZStream &buf, void *context) override;

    void FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const override;

    [[nodiscard]] TPZMaterial *NewMaterial() const override {
        return new TPZSlipMaterial(*this);
    }

    void SetPorePressure(STATE porePress, STATE hydroPress);

    /// [K_n, K_t] of the "Compliance" law (slip per unit traction)
    void SetCompliance(const TPZVec<STATE> &compliance);

    void SetSlidingLaw(ESlidingLaw law) { fSlidingLaw = law; }

    [[nodiscard]] ESlidingLaw SlidingLaw() const { return fSlidingLaw; }

    /// Penalty K of the "ResidualStrength" law (larger = closer to the target)
    void SetSlipPenalty(REAL penalty) { fSlipPenalty = penalty; }

    /// Residual cohesion c_r and friction angle phi_r (degrees) of the "ResidualStrength" law
    void SetResidualStrength(REAL cohesion, REAL frictionDegrees);

    /// tau_r = max(c_r - sigma'_n tan(phi_r), 0)
    [[nodiscard]] REAL ResidualStrength(STATE sigNEff) const {
        return std::max(fResidualCohesion - sigNEff * fResidualTanPhi, REAL(0.));
    }

    /// True when the target of the sliding elements depends on the solution (fixed-point iteration needed)
    [[nodiscard]] bool TargetDependsOnSolution() const {
        return fSlidingLaw == ESlidingLaw::ResidualStrength && fResidualTanPhi != 0. && !fSliding.empty();
    }

    void SetCriterionParameters(REAL cohesion, REAL friction);

    REAL failureCriteria(TPZVec<STATE> &tension);

    REAL slipTendency(const TPZVec<TPZMaterialDataT<STATE>> &datavec); 

    TPZFaultStress &FaultStress() { return fFault; }

    /// The fault element with geometric Id gelId slides from now on; sign = direction s of its shear (+1 or -1)
    void SetSliding(int64_t gelId, int sign);

    [[nodiscard]] bool IsSliding(int64_t gelId) const { return fSliding.find(gelId) != fSliding.end(); }

    /// Shear direction s stored at activation (0 if locked)
    [[nodiscard]] int SlipSign(int64_t gelId) const {
        auto it = fSliding.find(gelId);
        return it == fSliding.end() ? 0 : it->second;
    }

    [[nodiscard]] int64_t NSliding() const { return static_cast<int64_t>(fSliding.size()); }

    /// Displacement jump [u] = u+ - u- at x of fault element gelId, the + side being the one n = (t_y, -t_x) points to
    using JumpFunction = std::function<void (int64_t gelId, const TPZVec<REAL> &x, TPZVec<STATE> &jump)>;

    /// Gives the material access to the jump of the broken displacement (outputs SlipT, SlipN; zero without it)
    void SetJumpFunction(JumpFunction jump) { fJump = jump; }

    void SetActivation(EFaultActivation activation) { fActivation = activation; }

    [[nodiscard]] EFaultActivation Activation() const { return fActivation; }


protected:

    /** @brief Problem dimension */
    int fDim = -1;

    /// Number of state variables
    int fNState = 1;

    /** @brief Problem pore-pressure */
    STATE fpp = 0.0;

    /** @brief Fault stress state: tractions, pressure, Mohr-Coulomb (shared with the other fault material) */
    TPZFaultStress fFault;

    /** @brief [K_n, K_t] of the "Compliance" law (slip per unit traction) */
    TPZManVector<STATE,3> fCompliance = TPZManVector<STATE,3>(3, 0.);

    /** @brief Law of the sliding elements */
    ESlidingLaw fSlidingLaw = ESlidingLaw::ResidualStrength;

    /** @brief Penalty K, residual cohesion c_r and tan(phi_r) of the "ResidualStrength" law */
    REAL fSlipPenalty = 1.e8;
    REAL fResidualCohesion = 0.;
    REAL fResidualTanPhi = 0.;

    /** @brief Geometric element Id of each sliding element --> shear direction s; all others are locked */
    std::map<int64_t, int> fSliding;

    void ContributeResidualStrength(const TPZMaterialDataT<STATE> &data, int sign, REAL weight,
                                    TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef);

    /** @brief Jump of the broken displacement across the fault (set by sources.cpp) */
    JumpFunction fJump;

    /** @brief Activation mode of this fault */
    EFaultActivation fActivation = EFaultActivation::Criterion;

};


#endif
