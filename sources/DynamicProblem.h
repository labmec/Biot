#ifndef DYNAMICPROBLEM_H
#define DYNAMICPROBLEM_H

#include <string>
#include <iostream>
#include "pzlog.h"
#include <Elasticity/TPZElasticity2D.h>
#include <Elasticity/TPZElasticity3D.h>
#include <Elasticity/TPZHybridElasticity2D.h>
#include <Elasticity/TPZHybridElasticity3D.h>
#include "TPZDynamicElasticity.h"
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

    // Types
    using LoadFunction = std::function<void(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res)>;
    using LoadFunctionBC = std::function<void(const TPZVec<REAL> &x, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal)>;
    enum class AssemblyMode {EStiff, EMass};
    using InitialFunction = TPZDynamicHybridElasticity2D::ProjectionFunction;
    using ExactSolution = std::function<void(const TPZVec<REAL> &x, REAL t, TPZVec<STATE> &u, TPZVec<STATE> &v,
                                             TPZFMatrix<STATE> &gradU)>;
    using MeanExact = std::function<void(TPZGeoEl *gel, TPZVec<STATE> &r)>;
    using ExactFaceWork = std::function<STATE(const TPZVec<REAL> &xa, const TPZVec<REAL> &xb, const TPZVec<REAL> &normal,
                                              REAL tn, REAL tn1)>;
    struct EnergyValues {
        STATE kinetic = 0.;
        STATE strain = 0.;
    };
    struct EnergyErrors {
        STATE energyNorm = 0.;
        STATE exactEnergy = 0.;
        STATE l2Displacement = 0.;
    };

    // 1. Setup: meshes and analysis
    DynamicSimulation(json inutFile);
    TPZGeoMesh* GenerateGeoMesh();
    TPZGeoMesh* Generate1DGeoMesh(double length = 1.0, int nEls = 1);
    TPZCompMesh* CreateCompMesh();
    TPZCompMesh* CreateGeneralCompMesh();
    bool IsCondensed() const { return fCondensed; }
    TPZLinearAnalysis* SetAnalysis(RenumType renumtype = RenumType::ENone);

    // 2. Problem data
    void SetLoadFunction(LoadFunction load);
    void SetLoadFunctionBC(LoadFunctionBC load);
    void SetInitialDisplacementFunction(InitialFunction u0) { fInitialDisplacementFunction = u0; }
    void SetInitialVelocityFunction(InitialFunction v0) { fInitialVelocityFunction = v0; }
    void SetExactSolution(ExactSolution exact) { fExactSolution = exact; }
    void SetExactFaceWork(ExactFaceWork work) { fExactFaceWork = work; }
    void SetCurrentTime(STATE time);
    void SetTimeStep(const REAL timeStep);
    void SetNumSteps(const REAL NSteps);

    // 3. Static problem
    void SolveStaticProblem();

    // 4. Newmark: initial state (H1 and full hybrid)
    void Initialize();
    void SetInitialDisplacement();
    void SetInitialVelocity();
    TPZFMatrix<STATE> ProjectFunctionH1(const InitialFunction &w, ProjectionTarget target);
    void L2Projection(const InitialFunction &w, int intOrder = -1);
    void CalculateInitialAcceleration();

    // 5. Newmark: matrices and effective system
    void SetAssemblyMode(AssemblyMode mode, bool useMassBCPenalty = false);
    void AssembleMatrices(bool compInitAcceleration = false);
    void CalculateEffSystem();

    // 6. Newmark: time loop
    void NewmarkMethod();
    void CalculatePredictions(TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);
    void CalculateEquilibrium(TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);
    void CorrectPredictions(TPZFMatrix<STATE> &a_next, TPZFMatrix<STATE> &v_next, TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    // 7. RK4 on the condensed velocity-stress system
    void GlobalEquationSpaces(TPZVec<int> &space) const;
    void AssembleCondensedMeanSystem();
    void CheckMeanMass();
    void BuildRK4Matrices();
    void CalculateInitialCondition();
    void CheckMeanProjection(const MeanExact &exactU0 = nullptr, const MeanExact &exactV0 = nullptr);
    void RungeKutta4th();
    void ComputeStages(const TPZFMatrix<STATE> &yn, TPZFMatrix<STATE> &k1, TPZFMatrix<STATE> &k2, TPZFMatrix<STATE> &k3, TPZFMatrix<STATE> &k4);
    void CheckRK4Step();

    // 8. Hybrid utilities
    void SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode mode);
    void SetFullSolution(const TPZFMatrix<STATE> &U);
    TPZFMatrix<STATE> GetFullSolution() const;
    void EquationSpaceMap(TPZVec<int> &space, TPZVec<int> &condensed) const;

    // 9. Output and Post-Process
    void GenerateOutFile();
    void SaveResults();
    void PostProcessTimeStep(int dimToPost, int step);
    const TPZFMatrix<STATE> &Displacement() const { return fDisplacement; }
    const TPZFMatrix<STATE> &Velocity() const { return fVelocity; }
    const TPZFMatrix<STATE> &Acceleration() const { return fAcceleration; }

    // 10. Energy and errors
    EnergyValues ComputeEnergy(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V);
    EnergyErrors ComputeEnergyError(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V, REAL time, int extraOrder = 4);
    void SetElementEnergyBalance(bool on) { fElementBalanceOn = on; }

private:

    // Types
    struct PointFields {
        TPZManVector<REAL, 3> x;
        REAL weight = 0.;
        STATE rho = 0.;
        int nstate = 0, nstrain = 0;
        int64_t gelIndex = -1;
        TPZManVector<STATE, 3> uh, vh, epsh;
        TPZFNMatrix<9, STATE> D;
    };
    struct Probe {
        TPZManVector<REAL, 3> x;
        int64_t elIndex = -1;
        TPZManVector<REAL, 3> qsi;
    };
    struct MeanBlock {
        TPZGeoEl *gel = nullptr;
        int64_t pos = -1;
    };
    struct InterfaceBlock {
        int64_t elementGel = -1;
        int64_t faceKey = -1;
        bool interiorFace = false;
        TPZManVector<REAL, 3> xa, xb, normal;
        TPZManVector<int64_t, 60> eqs;
        TPZFNMatrix<400, STATE> ek;
    };
    struct ElementBalanceStats {
        STATE energy0 = 0.;
        STATE maxResidual = 0.;
        STATE maxInterfaceWork = 0.;
        STATE maxSumInterfaceWork = 0.;
        STATE maxInteriorFaceSum = 0.;
        STATE maxBoundaryFaceWork = 0.;
        STATE maxFaceFlux = 0.;
        STATE maxFaceWorkError = 0.;
        STATE maxExactFaceWork = 0.;
        int stepMaxFaceWorkError = -1;
    };

    // 4. Newmark: initial state
    TPZFMatrix<STATE> ProjectFunction(const InitialFunction &w, TPZDynamicHybridElasticity2D::ProjectionTarget target);
    void CalculateInitialAccelerationHybrid();

    // 7. RK4
    void MeanBlocks(std::vector<MeanBlock> &blocks) const;
    bool CheckCondensedMassFactorization(const TPZMatrix<STATE> &mat) const;
    TPZFMatrix<STATE> ProjectMean(const InitialFunction &w);
    void AdvanceRK4(TPZFMatrix<STATE> &y, TPZFMatrix<STATE> &umean, const TPZFMatrix<STATE> &k1,
                    const TPZFMatrix<STATE> &k2, const TPZFMatrix<STATE> &k3, const TPZFMatrix<STATE> &k4);

    // 8. Hybrid utilities
    void ZeroMultiplierSlots(TPZFMatrix<STATE> &U) const;
    bool IsFullHybrid() const;
    void ConfigureSaddlePointSolver(TPZMatrix<STATE> &mat) const;
    void CheckSaddlePointFactorization(const TPZMatrix<STATE> &mat, const std::string &where) const;

    // 10. Energy, errors and probes
    void IntegrateVolumeFields(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V, int extraOrder,
                               const std::function<void(const PointFields &)> &integrand);
    bool ComputeErrorFields();
    TPZCompMesh *DisplacementFieldMesh() const;
    TPZFMatrix<STATE> ToDisplacementMesh(const TPZFMatrix<STATE> &W);
    void ElementEquations(TPZInterpolationSpace *intel, TPZVec<int64_t> &eqs) const;
    bool LocatePoint(const TPZVec<REAL> &x, Probe &probe) const;
    void EvaluateAtProbe(const Probe &probe, const TPZFMatrix<STATE> &Wmesh, TPZVec<STATE> &w) const;
    bool SetupProbes();
    void WriteProbes(std::ostream &out, int step, STATE time);
    bool SetupNodes();
    void WriteNodes(std::ostream &out, int step, STATE time);
    std::map<int64_t, STATE> ElementEnergies(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V);
    void SetupElementBalance();
    void WriteElementBalance(std::ostream &out, int step, STATE time, const TPZFMatrix<STATE> &Uprev,
                             const TPZFMatrix<STATE> &Unext, const TPZFMatrix<STATE> &Vnext,
                             const TPZFMatrix<STATE> &Fprev, const TPZFMatrix<STATE> &Fnext);
    void ReportElementBalance() const;

    // Members: input, meshes, analysis
    json fInputFile;
    TPZGeoMesh* fGmesh = nullptr;
    TPZCompMesh* fCmesh = nullptr;
    TPZLinearAnalysis* fAnalysis = nullptr;
    std::set<int> fVolElsIds;
    std::set<int> fBcElsIds;
    bool fCondensed = false;

    // Members: time
    STATE fCurrentTime = 0.;
    REAL fDt = 0.;
    int fNSteps = 0;

    // Members: problem functions
    LoadFunction fLoadFunction;
    LoadFunctionBC fLoadFunctionBC;
    InitialFunction fInitialDisplacementFunction;
    InitialFunction fInitialVelocityFunction;
    ExactSolution fExactSolution;
    ExactFaceWork fExactFaceWork;

    // Members: static problem
    TPZFMatrix<STATE> fStaticSolution;
    bool fStaticSolved = false;

    // Members: Newmark (fStiffMatrix and fMassMatrix are reused by RK4)
    REAL fBeta = 0.25;
    REAL fGamma = 0.5;
    TPZAutoPointer<TPZMatrix<STATE>> fStiffMatrix;
    TPZAutoPointer<TPZMatrix<STATE>> fMassMatrix;
    TPZAutoPointer<TPZMatrix<STATE>> fDampMatrix;
    TPZAutoPointer<TPZMatrix<STATE>> fEffectiveSys;
    TPZFMatrix<STATE> fLoadVector;
    TPZFMatrix<STATE> fDisplacement;
    TPZFMatrix<STATE> fVelocity;
    TPZFMatrix<STATE> fAcceleration;
    bool fEffectiveFactorizationChecked = false;

    // Members: RK4
    TPZAutoPointer<TPZMatrix<STATE>> fCondensedMeanSystem;
    TPZAutoPointer<TPZMatrix<STATE>> fMassFactored;
    TPZFMatrix<STATE> fMeanDisplacement;
    TPZFMatrix<STATE> fLoadLambda0;
    TPZFMatrix<STATE> fStageLoad;
    STATE fStageLoadTime = 0.;
    bool fStageLoadValid = false;

    // Members: output and probes
    TPZAutoPointer<std::ofstream> fSolutionFile{nullptr};
    TPZAutoPointer<std::ofstream> fVelocityFile{nullptr};
    TPZAutoPointer<std::ofstream> fAccelerationFile{nullptr};
    json fVtkSeries = {
                    {"file-series-version", "1.0"},
                    {"files", json::array()}
                    };
    std::vector<Probe> fProbes;
    std::vector<Probe> fNodes;

    // Members: element energy balance (full hybrid)
    bool fElementBalanceOn = false;
    std::vector<int64_t> fEquationOwner;
    std::vector<InterfaceBlock> fInterfaceBlocks;
    std::map<int64_t, STATE> fElementEnergyPrev;
    ElementBalanceStats fElementBalanceStats;
};

#endif
