#include "TPZSlipMaterial.h"
#include <cstring>

void TPZSlipMaterial::Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, 
                                    TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) {

    if (datavec[0].gelElId < 0) DebugStop();
    const int sign = SlipSign(datavec[0].gelElId);
    if (sign == 0) return;
    if (fSlidingLaw == ESlidingLaw::ResidualStrength) {
        ContributeResidualStrength(datavec[0], sign, weight, ek, ef);
        return;
    }

    TPZFMatrix<REAL> &dphi = datavec[0].dphix;
    TPZFMatrix<REAL> &phiT = datavec[0].phi;
    int64_t nshape = phiT.Rows();

    //const  TPZFNMatrix<9,REAL> &axes = datavec[0].axes;
    TPZFNMatrix<9,REAL> axes(fNState, fDim, 0.0);
    TPZFNMatrix<9,REAL> normal(fNState, 1, 0.0);

    if (fDim+1 == 3) {
        for(int i = 0; i < 3; i++) {
            axes(i, 0) = datavec[0].axes(0, i);
            axes(i, 1) = datavec[0].axes(1, i);
        }
        normal(0, 0) = axes(1, 0) * axes(2, 1) - axes(2, 0) * axes(1, 1);
        normal(1, 0) = axes(2, 0) * axes(0, 1) - axes(0, 0) * axes(2, 1);
        normal(2, 0) = axes(0, 0) * axes(1, 1) - axes(1, 0) * axes(0, 1);
    }
    else {
        axes(0, 0) = datavec[0].axes(0, 0);
        axes(1, 0) = datavec[0].axes(0, 1);
        normal(0, 0) = axes(1, 0);
        normal(1, 0) = -axes(0, 0);
    }

    REAL n_norm = std::sqrt(normal(0, 0)*normal(0, 0) + normal(1, 0)*normal(1, 0)); //! Generalize this
    REAL t_norm = std::sqrt(axes(0, 0)*axes(0, 0) + axes(1, 0)*axes(1, 0)); //! Generalize this
    if (n_norm > 1e-12) {
        normal(0, 0) /= n_norm;
        normal(1, 0) /= n_norm;
    }
    for (int i = 0; i < fNState; i++) {
        axes(i, 0) /= t_norm;
    }

    TPZFNMatrix<10,STATE> nn(fNState, fNState, 0.0); // n outer n
    TPZFNMatrix<10,STATE> tt(fNState, fNState, 0.0); // axes outer axes
    TPZFNMatrix<10,STATE> Kn(fNState, fNState, 0.0); 
    TPZFNMatrix<10,STATE> Kt(fNState, fNState, 0.0); 
    TPZFNMatrix<400,STATE> phivec(nshape*fNState, fNState, 0.0); // Voigt notation
    TPZFNMatrix<400,STATE> phivecN(nshape*fNState, fNState, 0.0); // Voigt notation
    TPZFNMatrix<400,STATE> phivecT(nshape*fNState, fNState, 0.0); // Voigt notation
    TPZFNMatrix<400,STATE> Knphivec(nshape*fNState, fNState, 0.0); // Voigt notation
    TPZFNMatrix<400,STATE> Ktphivec(nshape*fNState, fNState, 0.0); // Voigt notation

    for (int i = 0; i < nshape; i++) {
        for (int s = 0; s < fNState; s++) {
            phivec(fNState * i + s, s) = phiT(i, 0);
        }
    }

    for(int i = 0; i < fNState; i++){
        for(int j = 0; j < fNState; j++){
            nn(i, j) = normal(i,0)*normal(j,0);
            tt(i, j) = axes(i, 0)*axes(j, 0);
        }
    }

    nn.MultiplyByScalar(fCompliance[0], Kn);
    tt.MultiplyByScalar(fCompliance[1], Kt);
    phivec.Multiply(nn,phivecN);
    phivec.Multiply(tt,phivecT);
    phivec.Multiply(Kn, Knphivec);
    phivec.Multiply(Kt, Ktphivec);


    REAL factor = weight;
    ek.AddContribution(0, 0, phivec, 0, Knphivec, 1, -factor); 
    ek.AddContribution(0, 0, phivec, 0, Ktphivec, 1, -factor); 
}

void TPZSlipMaterial::ContributeResidualStrength(const TPZMaterialDataT<STATE> &data, int sign, REAL weight,
                                                 TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) {

    if (fDim != 1 || fNState != 2) DebugStop(); // 2D faults only

    // total traction of the last solution at this point (lambda in data.sol)
    TPZFaultPoint point;
    fFault.Evaluate(data, fDim, point);

    REAL t[2] = {data.axes(0, 0), data.axes(0, 1)};
    const REAL tNorm = std::sqrt(t[0] * t[0] + t[1] * t[1]);
    t[0] /= tNorm;
    t[1] /= tNorm;

    // lambda*_t = s tau_r - (S0 n).t, with (S0 n).t = T.t - lambda.t
    const STATE lambdaT = data.sol[0][0] * t[0] + data.sol[0][1] * t[1];
    const STATE target = sign * ResidualStrength(point.sigNEff) - (point.tau - lambdaT);

    // - K int (mu.t) (lambda.t - lambda*_t): with the interface coupling, [u_t] = K (lambda_t - lambda*_t)
    const TPZFMatrix<REAL> &phi = data.phi;
    const int64_t nshape = phi.Rows();
    const REAL factor = weight * fSlipPenalty;
    for (int64_t i = 0; i < nshape; i++) {
        for (int a = 0; a < 2; a++) {
            const REAL vi = phi(i, 0) * t[a];
            ef(2 * i + a, 0) -= factor * vi * target;
            for (int64_t j = 0; j < nshape; j++) {
                for (int b = 0; b < 2; b++) {
                    ek(2 * i + a, 2 * j + b) -= factor * vi * phi(j, 0) * t[b];
                }
            }
        }
    }
}

int TPZSlipMaterial::ClassId() const {
    return Hash("TPZSlipMaterial") ^ TBase::ClassId() << 1;
}

void TPZSlipMaterial::Write(TPZStream &buf, int withclassid) const {
    TPZMaterial::Write(buf, withclassid);
    if (fDim < 1 || fDim > 3) {
        DebugStop();
    }
    buf.Write(&fDim);
    buf.Write(&fNState);
}

void TPZSlipMaterial::Read(TPZStream &buf, void *context) {
    TPZMaterial::Read(buf, context);
    buf.Read(&fDim);
    buf.Read(&fNState);
}

void TPZSlipMaterial::FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const {
    for (auto i = 0; i < datavec.size(); i++) {
        datavec[i].SetAllRequirements(false);
        datavec[i].fActiveApproxSpace = false;
        datavec[i].fNeedsSol = true;
    }
}

int TPZSlipMaterial::VariableIndex(const std::string &name) const {
    if (!strcmp("SigN", name.c_str())) return 1;
    if (!strcmp("SigT", name.c_str())) return 2;
    if (!strcmp("SigT_SigN", name.c_str())) return 3;
    if (!strcmp("TractionNorm", name.c_str())) return 4;
    if (!strcmp("PorePressure", name.c_str())) return 5;
    if (!strcmp("SlipTendency", name.c_str())) return 6;
    if (!strcmp("Failure", name.c_str())) return 7;
    if (!strcmp("SigNEff", name.c_str())) return 8;
    if (!strcmp("CFF", name.c_str())) return 9;
    if (!strcmp("Sliding", name.c_str())) return 10;
    if (!strcmp("SlipT", name.c_str())) return 11;
    if (!strcmp("SlipN", name.c_str())) return 12;
    if (!strcmp("Lambda", name.c_str())) return 13;
    if (!strcmp("Traction", name.c_str())) return 14;

    return -1;
}

int TPZSlipMaterial::NSolutionVariables(int var) const {

    switch(var) {
		case 0:
			return 2;
        case 1:
        case 2:
        case 3:
        case 5:
        case 6:
        case 7:
        case 8:
        case 9:
        case 10:
        case 11:
        case 12:
            return 1;
        case 13:
        case 14:
            return fDim+1;
        case 4:
            return 3;
		default:
			return TPZMaterial::NSolutionVariables(var);
	}  
}

void TPZSlipMaterial::SetPorePressure(STATE porePress, STATE hydroPress) {
    fpp = porePress;
    fFault.SetLegacyPressure(hydroPress);
}

void TPZSlipMaterial::SetCompliance(const TPZVec<STATE> &compliance){
    fCompliance = compliance;
}

void TPZSlipMaterial::SetResidualStrength(REAL cohesion, REAL frictionDegrees) {
    fResidualCohesion = cohesion;
    fResidualTanPhi = std::tan(frictionDegrees * M_PI / 180.0);
}

void TPZSlipMaterial::SetSliding(int64_t gelId, int sign) {
    if (sign != 1 && sign != -1) DebugStop();
    fSliding[gelId] = sign;
}

void TPZSlipMaterial::SetCriterionParameters(REAL cohesion, REAL friction) {
    fFault.SetCriterion(cohesion, friction);
}

REAL TPZSlipMaterial::failureCriteria(TPZVec<STATE> &tension) {
    // tension = [sigma'_n, tau]: Coulomb ratio |tau| / (c - sigma'_n tan(phi)), -1 when the strength is <= 0
    const REAL strength = fFault.Strength(tension[0]);
    return (strength > 0.) ? std::abs(tension[1]) / strength : -1.;
}

REAL TPZSlipMaterial::slipTendency(const TPZVec<TPZMaterialDataT<STATE>> &datavec) {
    TPZFaultPoint point;
    fFault.Evaluate(datavec[0], fDim, point);
    return point.coulombRatio;
}

void TPZSlipMaterial::Solution(const TPZVec<TPZMaterialDataT<STATE>> &datavec, int var, TPZVec<STATE> &solOut) {

    TPZFaultPoint point;
    fFault.Evaluate(datavec[0], fDim, point);

    switch (var) {
        case 1: solOut[0] = point.sigN; return;
        case 2: solOut[0] = point.tau; return;
        case 3: solOut[0] = point.slipTendency; return;
        case 4:
            for (int i = 0; i < fDim+1; i++)
                solOut[2] += std::sqrt(point.traction[i]*point.traction[i]);
            return;
        case 5: solOut[0] = point.pressure; return;
        case 6: solOut[0] = point.coulombRatio; return;
        case 7: solOut[0] = (point.cff >= 0.) ? 1.0 : 0.0; return;
        case 8: solOut[0] = point.sigNEff; return;
        case 9: solOut[0] = point.cff; return;
        case 10: solOut[0] = IsSliding(datavec[0].gelElId) ? 1.0 : 0.0; return;
        case 11:
        case 12: {
            solOut[0] = 0.;
            if (!fJump) return;
            if (fDim != 1) DebugStop();
            TPZManVector<STATE,3> jump(2, 0.);
            fJump(datavec[0].gelElId, datavec[0].x, jump);
            const REAL tx = datavec[0].axes(0,0), ty = datavec[0].axes(0,1);
            solOut[0] = (var == 11) ? jump[0]*tx + jump[1]*ty : jump[0]*ty - jump[1]*tx;
            return;
        }
        case 13:
            for (int i = 0; i < fDim+1; i++) solOut[i] = datavec[0].sol[0][i];
            return;
        case 14:
            for (int i = 0; i < fDim+1; i++) solOut[i] = point.traction[i];
            return;
        default: return;
    }
}
