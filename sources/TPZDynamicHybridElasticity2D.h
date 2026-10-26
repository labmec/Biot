#ifndef TPZDYNAMICHYBRIDELASTICITY2D_H
#define TPZDYNAMICHYBRIDELASTICITY2D_H

#include "Elasticity/TPZHybridElasticity2D.h"
#include "TPZMatBase.h"
#include "TPZMatCombinedSpaces.h"
#include "pzaxestools.h"
#include "TPZMaterialDataT.h"

class TPZDynamicHybridElasticity2D : public TPZHybridElasticity2D{
public:

    enum class AssemblyMode {EStiff, EMass};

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

private:

    void ContributeMass(const TPZVec<TPZMaterialDataT<STATE>> &datavec, 
                        REAL weight, 
                        TPZFMatrix<STATE> &ek);

    AssemblyMode fAssemblyMode = AssemblyMode::EStiff;

    STATE fDensity = 1.0;

    int fNState = 2; //2D
};


#endif
