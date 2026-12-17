#include "TPZNullMaterialSol.h"
#include <cstring>

void TPZNullMaterialSol::Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, 
                                    TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef) {
    return;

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

    // TPZFNMatrix<400,STATE> phivec(fNState, nshape*fNState, 0.0); // Voigt notation
    // for (int i = 0; i < nshape; i++) {
    //     for (int s = 0; s < fNState; s++) {
    //         phivec(s, fNState * i + s) = phiT(i, 0);
    //     }
    // }

    TPZFNMatrix<400,STATE> phivec(nshape*fNState, fNState, 0.0); // Voigt notation
    TPZFNMatrix<400,STATE> phivecN(nshape*fNState, fNState, 0.0); // Voigt notation
    TPZFNMatrix<400,STATE> phivecT(nshape*fNState, fNState, 0.0); // Voigt notation

    for (int i = 0; i < nshape; i++) {
        for (int s = 0; s < fNState; s++) {
            phivec(fNState * i + s, s) = phiT(i, 0);
        }
    }

    phivec.Multiply(normal,phivecN);
    phivec.Multiply(axes,phivecT);


    REAL factor = fStiffFault[0] * weight; 
    ek.AddContribution(0, 0, phivecN, 0, phivecN, 1, factor); 
    factor = fStiffFault[1] * weight;
    ek.AddContribution(0, 0, phivecT, 0, phivecT, 1, factor); 
}

int TPZNullMaterialSol::ClassId() const {
    return Hash("TPZNullMaterialSol") ^ TBase::ClassId() << 1;
}

void TPZNullMaterialSol::Write(TPZStream &buf, int withclassid) const {
    TPZMaterial::Write(buf, withclassid);
    if (fDim < 1 || fDim > 3) {
        DebugStop();
    }
    buf.Write(&fDim);
    buf.Write(&fNState);
}

void TPZNullMaterialSol::Read(TPZStream &buf, void *context) {
    TPZMaterial::Read(buf, context);
    buf.Read(&fDim);
    buf.Read(&fNState);
}

void TPZNullMaterialSol::FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const {
    for (auto i = 0; i < datavec.size(); i++) {
        datavec[i].SetAllRequirements(false);
        datavec[i].fActiveApproxSpace = false;
        datavec[i].fNeedsSol = true;
    }
}

int TPZNullMaterialSol::VariableIndex(const std::string &name) const {
    if (!strcmp("SigN", name.c_str())) return 1;
    if (!strcmp("SigT", name.c_str())) return 2;
    if (!strcmp("SigT_SigN", name.c_str())) return 3;
    if (!strcmp("TractionNorm", name.c_str())) return 4;
    if (!strcmp("PorePressure", name.c_str())) return 5;
    if (!strcmp("SlipTendency", name.c_str())) return 6;
    if (!strcmp("Failure", name.c_str())) return 7;
    if (!strcmp("SigNEff", name.c_str())) return 8;
    if (!strcmp("CFF", name.c_str())) return 9;

    return -1;
}

int TPZNullMaterialSol::NSolutionVariables(int var) const {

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
            return 1;
        case 4:
            return 3;
		default:
			return TPZMaterial::NSolutionVariables(var);
	}  
}

void TPZNullMaterialSol::SetPorePressure(STATE porePress, STATE hydroPress) {
    fpp = porePress;
    fFault.SetLegacyPressure(hydroPress);
}

void TPZNullMaterialSol::SetFaultStiff(TPZVec<STATE> &Kfault){
    fStiffFault = Kfault;
}

void TPZNullMaterialSol::SetCriterionParameters(REAL cohesion, REAL friction) {
    fFault.SetCriterion(cohesion, friction);
}

REAL TPZNullMaterialSol::failureCriteria(TPZVec<STATE> &tension) {
    // tension = [sigma'_n, tau]: Coulomb ratio |tau| / (c - sigma'_n tan(phi)), -1 when the strength is <= 0
    const REAL strength = fFault.Strength(tension[0]);
    return (strength > 0.) ? std::abs(tension[1]) / strength : -1.;
}

REAL TPZNullMaterialSol::slipTendency(const TPZVec<TPZMaterialDataT<STATE>> &datavec) {
    TPZFaultPoint point;
    fFault.Evaluate(datavec[0], fDim, point);
    return point.coulombRatio;
}

void TPZNullMaterialSol::Solution(const TPZVec<TPZMaterialDataT<STATE>> &datavec, int var, TPZVec<STATE> &solOut) {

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
        default: return;
    }
}
