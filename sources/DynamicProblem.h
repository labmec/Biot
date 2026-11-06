#ifndef DYNAMICPROBLEM_H
#define DYNAMICPROBLEM_H

#include <string>
#include <iostream>
#include "pzlog.h"
#include <Elasticity/TPZElasticity2D.h>
#include <Elasticity/TPZElasticity3D.h>
#include <Elasticity/TPZHybridElasticity2D.h>
#include <Elasticity/TPZHybridElasticity3D.h>
#include "TPZDynamicElasticity2D.h"
#include "TPZDynamicHybridElasticity2D.h"
#include "TPZLagrangeMultiplierCS.h"
#include <TPZLinearAnalysis.h>
#include "TPZSSpStructMatrix.h"
#include "pzfstrmatrix.h"
#include "pzstepsolver.h"
#include "TPZMultiphysicsCompMesh.h"
#include "TPZApproxCreator.h"
#include "TPZH1ApproxCreator.h"
#include "TPZNullMaterialCS.h"
#include "TPZNullMaterialSol.h"
#include "TPZSlipMaterial.h"
#include "TPZSimpleTimer.h"
#include "pzbuildmultiphysicsmesh.h"
#include "TPZVTKGenerator.h"
#include "TPZStructMatrixOMPorTBB.h"
#include "pzskylstrmatrix.h"
#include "TPZVTKGeoMesh.h"
#include "TPZGmshReader.h"
#include "TPZExtendGridDimension.h"
#include "pzintel.h"
#include "pzcondensedcompel.h"
#include <json.hpp>
using json = nlohmann::json;

#include "TPZRefPatternDataBase.h"
#include "TPZRefPatternTools.h"



class DynamicSimulation {
public:

    using LoadFunction = std::function<void(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res)>;

    using LoadFunctionBC = std::function<void(const TPZVec<REAL> &x, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal)>;

    enum class AssemblyMode {EStiff, EMass};

    DynamicSimulation(json inutFile);

    TPZGeoMesh* GenerateGeoMesh();

    TPZCompMesh* CreateCompMesh();

    TPZLinearAnalysis* SetAnalysis(RenumType renumtype = RenumType::ENone);

    void SetLoadFunction(LoadFunction load);

    void SetLoadFunctionBC(LoadFunctionBC load);

    void SetInitialDisplacement();
    
    void SetInitialVelocity();

    void SetCurrentTime(STATE time);

    void SetTimeStep(const REAL timeStep);

    void SetNumSteps(const REAL NSteps);

    void SetAssemblyMode(AssemblyMode mode); 

    void AssembleMatrices(bool compInitAcceleration = false);

    void Initialize();

    void SolveStaticProblem();

    void FilterDisplacement(int condType);

    void ApplyEquationFilter(int condType);

    void CalculateEffSystem();

    void CalculateInitialAcceleration();

    void CalculateEquilibrium(TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    void CalculatePredictions(TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    void CorrectPredictions(TPZFMatrix<STATE> &a_next, TPZFMatrix<STATE> &v_next, TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    void NewmarkMethod();

    void GenerateOutFile(const std::string& filename = "SimulationResults");

    void SaveResults();
    
    void PostProcessTimeStep(int dimToPost, int step);

private:
    
    json fInputFile;

    LoadFunction fLoadFunction;

    LoadFunctionBC fLoadFunctionBC;

    STATE fCurrentTime = 0.;

    REAL fDt = 0.; //time step

    int fNSteps = 0; //? Make it as (tf - ti) / dt

    REAL fBeta = 0.25;

    REAL fGamma = 0.5;

    TPZAutoPointer<TPZMatrix<STATE>> fMassMatrix;

    TPZAutoPointer<TPZMatrix<STATE>> fStiffMatrix;

    TPZAutoPointer<TPZMatrix<STATE>> fDampMatrix;

    TPZAutoPointer<TPZMatrix<STATE>> fEffectiveSys;

    TPZAutoPointer<TPZMatrix<STATE>> fConstraint;

    TPZFMatrix<STATE> fLoadVector;

    TPZFMatrix<STATE> fDisplacement;

    TPZFMatrix<STATE> fVelocity;

    TPZFMatrix<STATE> fAcceleration;

    TPZGeoMesh* fGmesh;

    TPZCompMesh* fCmesh;

    TPZLinearAnalysis* fAnalysis;

    std::set<int> fVolElsIds;

    std::set<int> fBcElsIds;

    TPZAutoPointer<std::ofstream> fSolutionFile{nullptr};

    json fVtkSeries = {
                    {"file-series-version", "1.0"},
                    {"files", json::array()}
                    };

    std::vector<std::pair<STATE, TPZFMatrix<STATE>>> fSavedSolutionVec;

    std::set<int> fStoreMatIds;
};

#endif