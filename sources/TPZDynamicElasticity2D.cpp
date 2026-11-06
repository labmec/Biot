#include "TPZDynamicElasticity2D.h"
    
    
TPZDynamicElasticity2D::TPZDynamicElasticity2D(int id, STATE E, STATE nu, STATE rho, STATE fx, STATE fy, STATE pp, int planestress) :
                            TPZElasticity2D(id,E,nu,fx,fy,pp,planestress) 
{
    fDensity = rho;
}

void TPZDynamicElasticity2D::Contribute(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    if (fAssemblyMode == AssemblyMode::EMass) {
        ContributeMass(data, weight, ek);
        return;
    }
    TPZElasticity2D::Contribute(data, weight, ek, ef);
}

void TPZDynamicElasticity2D::ContributeBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek,TPZFMatrix<STATE> &ef,TPZBndCondT<STATE> &bc)
{
    if (fAssemblyMode == AssemblyMode::EMass) {
        ContributeMassBC(data, weight, ek, ef, bc);
        return;
    }

    TPZElasticity2D::ContributeBC(data, weight, ek, ef, bc);
}

void TPZDynamicElasticity2D::ContributeMass(const TPZMaterialDataT<STATE> &data,  REAL weight, TPZFMatrix<STATE> &ek){
    
    auto &phi = data.fH1.fPhi;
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

void TPZDynamicElasticity2D::ContributeMassBC(const TPZMaterialDataT<STATE> &data,  REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef,
                                   TPZBndCondT<STATE> &bc){
    
	const TPZFMatrix<REAL> &phi = data.phi;
    const auto &BIGNUMBER  = TPZMaterial::fBigNumber;
    int phr = phi.Rows();
	short in,jn;
    auto bcLoadCases = dynamic_cast<TPZMatLoadCasesBC<STATE>&>(bc);

    if (bc.Type() == 0){
        for(in = 0 ; in < phr; in++) {
            for (int il = 0; il<NumLoadCases(); il++)
            {
                ef(2*in,il)   += BIGNUMBER * bc.Val2()[2*il+0] * phi(in,0) * weight;        // forced v2 displacement
                ef(2*in+1,il) += BIGNUMBER * bc.Val2()[2*il+1] * phi(in,0) * weight;        // forced v2 displacement
            }
            for (jn = 0 ; jn < phi.Rows(); jn++)
            {
                ek(2*in,2*jn)     += BIGNUMBER * phi(in,0) *phi(jn,0) * weight;
                ek(2*in+1,2*jn+1) += BIGNUMBER * phi(in,0) *phi(jn,0) * weight;
            }
        }
    }
}
