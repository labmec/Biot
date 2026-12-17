#ifndef TPZFAULTSTRESS_H
#define TPZFAULTSTRESS_H

#include "TPZMaterialDataT.h"
#include <functional>
#include <map>

/**
 * @brief Fault stress state at a point of a lambda (interface) element, used by TPZSlipMaterial (the fault material,
 * locked or sliding per element) and TPZNullMaterialSol (locked only; used by the unused CreateCompMesh3D).
 *
 * Conventions (tension positive): lambda = sigma . n, with n = (t_y, -t_x) and t the first axis of the lambda element
 * (lambda sign patch test, 2026-12-17: all interfaces and orientations, to 7e-12).
 *   T        = lambda + S0 n               total traction (superposition: lambda is the change from S0)
 *   sigma_n  = T . n,  tau = T . t         tau > 0: right-lateral shear in the x-y plane (independent of the element
 *                                          orientation); 3D: tau = |T - sigma_n n|
 *   p_f      = max(p side A, p side B) + legacy fault pressure (FaultData PreStress[0] + StepStress[0] s/Steps)
 *   sigma'_n = sigma_n + p_f               Terzaghi (alpha = 1) on the fault
 *   CFF      = |tau| - (c - sigma'_n tan(phi)),  failure when CFF >= 0
 */
struct TPZFaultPoint {
    TPZManVector<STATE,3> traction = TPZManVector<STATE,3>(3, 0.);
    STATE sigN = 0.;
    STATE tau = 0.;
    STATE pressure = 0.;
    STATE sigNEff = 0.;
    STATE cff = 0.;
    STATE coulombRatio = -1.;   // |tau| / (c - sigma'_n tan(phi)); -1 when the shear strength is <= 0
    STATE slipTendency = -1.;   // |tau| / (-sigma'_n); -1 when sigma'_n >= 0
};

class TPZFaultStress {
public:
    /// S0 = [xx, yy, xy, zz] and pore pressure p of layer (matId) at x, for the load-step fraction s/Steps
    using LayerStateFunction = std::function<void (const TPZVec<REAL> &x, int layer, REAL stepFraction,
                                                   TPZVec<STATE> &stress0, STATE &pressure)>;

    void SetLayerState(LayerStateFunction func) { fLayerState = func; }

    /// Geometric element Id of each lambda element --> matIds of the layers on its two sides (second = -1 if one side)
    void SetSides(const std::map<int64_t, std::pair<int,int>> &sides) { fSides = sides; }

    void SetStepFraction(REAL stepFraction) { fStepFraction = stepFraction; }

    void SetLegacyPressure(STATE pressure) { fLegacyPressure = pressure; }

    void SetCriterion(REAL cohesion, REAL frictionDegrees);

    /// Strength c - sigma'_n tan(phi)
    REAL Strength(STATE sigNEff) const { return fCohesion - sigNEff * fTanPhi; }

    /// Fault state at the point of data (lambda in data.sol[0], x, axes, gelElId); dim = dimension of the fault element
    void Evaluate(const TPZMaterialDataT<STATE> &data, int dim, TPZFaultPoint &point) const;

protected:
    LayerStateFunction fLayerState;
    std::map<int64_t, std::pair<int,int>> fSides;
    REAL fStepFraction = 0.;
    STATE fLegacyPressure = 0.;
    REAL fCohesion = 0.;
    REAL fTanPhi = 0.;
};

#endif
