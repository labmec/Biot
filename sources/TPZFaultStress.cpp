#include "TPZFaultStress.h"
#include <cmath>

void TPZFaultStress::SetCriterion(REAL cohesion, REAL frictionDegrees) {
    fCohesion = cohesion;
    fTanPhi = std::tan(frictionDegrees * M_PI / 180.0);
}

void TPZFaultStress::Evaluate(const TPZMaterialDataT<STATE> &data, int dim, TPZFaultPoint &point) const {

    const int nstate = dim + 1;
    const TPZFMatrix<REAL> &axes = data.axes;
    TPZManVector<REAL,3> n(3, 0.), t(3, 0.);
    for (int i = 0; i < nstate; i++) t[i] = axes(0, i);
    if (nstate == 3) {
        n[0] = axes(0, 1) * axes(1, 2) - axes(0, 2) * axes(1, 1);
        n[1] = axes(0, 2) * axes(1, 0) - axes(0, 0) * axes(1, 2);
        n[2] = axes(0, 0) * axes(1, 1) - axes(0, 1) * axes(1, 0);
    }
    else {
        n[0] = axes(0, 1);
        n[1] = -axes(0, 0);
    }
    const REAL nNorm = std::sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    for (int i = 0; i < 3; i++) n[i] /= nNorm;

    TPZManVector<STATE,3> &T = point.traction;
    T.Fill(0.);
    for (int i = 0; i < nstate; i++) T[i] = data.sol[0][i];

    STATE pressure = fLegacyPressure;
    if (fLayerState) {
        if (nstate != 2) DebugStop();
        auto it = fSides.find(data.gelElId);
        if (it == fSides.end()) DebugStop();
        TPZManVector<STATE,4> S0a(4, 0.), S0b(4, 0.);
        STATE pa = 0., pb = 0.;
        fLayerState(data.x, it->second.first, fStepFraction, S0a, pa);
        if (it->second.second >= 0) fLayerState(data.x, it->second.second, fStepFraction, S0b, pb);
        else { S0b = S0a; pb = pa; }
        // S0 n: mean of the two sides (equal when CheckInSituInterfaces passes)
        const STATE sxx = 0.5 * (S0a[0] + S0b[0]), syy = 0.5 * (S0a[1] + S0b[1]), sxy = 0.5 * (S0a[2] + S0b[2]);
        T[0] += sxx * n[0] + sxy * n[1];
        T[1] += sxy * n[0] + syy * n[1];
        pressure += std::max(pa, pb);
    }

    point.sigN = 0.;
    for (int i = 0; i < nstate; i++) point.sigN += T[i] * n[i];
    if (nstate == 2) {
        point.tau = T[0] * t[0] + T[1] * t[1];
    }
    else {
        STATE tau2 = 0.;
        for (int i = 0; i < 3; i++) tau2 += (T[i] - point.sigN * n[i]) * (T[i] - point.sigN * n[i]);
        point.tau = std::sqrt(tau2);
    }
    point.pressure = pressure;
    point.sigNEff = point.sigN + pressure;

    const STATE absTau = std::abs(point.tau);
    const REAL strength = Strength(point.sigNEff);
    point.cff = absTau - strength;
    point.coulombRatio = (strength > 0.) ? absTau / strength : -1.;
    point.slipTendency = (point.sigNEff < 0.) ? absTau / (-point.sigNEff) : -1.;
}
