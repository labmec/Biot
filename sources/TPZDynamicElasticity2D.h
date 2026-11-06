#ifndef TPZDYNAMICELASTICITY2D_H
#define TPZDYNAMICELASTICITY2D_H

#include "Elasticity/TPZElasticity2D.h"
#include "TPZMatBase.h"
#include "TPZMatSingleSpace.h"
#include "pzaxestools.h"
#include "TPZMaterialDataT.h"

class TPZDynamicElasticity2D : public TPZElasticity2D{
public:

    enum class AssemblyMode {EStiff, EMass};

    TPZDynamicElasticity2D(int id, STATE E, STATE nu, STATE rho, STATE fx, STATE fy, STATE pp, int planestress = 1);

    virtual void Contribute(const TPZMaterialDataT<STATE> &data,
                    REAL weight,
                    TPZFMatrix<STATE> &ek,
                    TPZFMatrix<STATE> &ef) override;

    virtual void ContributeBC(const TPZMaterialDataT<STATE> &data,
                              REAL weight, TPZFMatrix<STATE> &ek,
                              TPZFMatrix<STATE> &ef,
                              TPZBndCondT<STATE> &bc) override;

    TPZMaterial *NewMaterial() const override {
        return new TPZDynamicElasticity2D(*this);
    }

    void SetAssemblyMode(AssemblyMode mode) {
        fAssemblyMode = mode;

    }

private:

    void ContributeMass(const TPZMaterialDataT<STATE> &data, 
                        REAL weight, 
                        TPZFMatrix<STATE> &ek);

    void ContributeMassBC(const TPZMaterialDataT<STATE> &data,
                              REAL weight, TPZFMatrix<STATE> &ek,
                              TPZFMatrix<STATE> &ef,
                              TPZBndCondT<STATE> &bc);

    AssemblyMode fAssemblyMode = AssemblyMode::EStiff;

    STATE fDensity = 1.0;

    int fNState = 2; //2D
};


#endif
