#include "TPZDynamicHybridElasticity2D.h"
    
    
TPZDynamicHybridElasticity2D::TPZDynamicHybridElasticity2D(int id, STATE E, STATE nu, STATE rho, STATE fx, STATE fy, STATE pp, int planestress) :
                            TPZHybridElasticity2D(id,E,nu,fx,fy,pp,planestress) 
{
    fDensity = rho;
}

void TPZDynamicHybridElasticity2D::Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
    if (fAssemblyMode == AssemblyMode::EMass) {
        ContributeMass(datavec, weight, ek);
        return;
    }
    TPZHybridElasticity2D::Contribute(datavec, weight, ek, ef);
}

void TPZDynamicHybridElasticity2D::ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek,TPZFMatrix<STATE> &ef,TPZBndCondT<STATE> &bc)
{
    if (fAssemblyMode == AssemblyMode::EMass) {
        return;
    }

    TPZHybridElasticity2D::ContributeBC(datavec, weight, ek, ef, bc);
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