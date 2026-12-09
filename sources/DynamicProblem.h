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

    using LoadFunction = std::function<void(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res)>;

    using LoadFunctionBC = std::function<void(const TPZVec<REAL> &x, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal)>;

    enum class AssemblyMode {EStiff, EMass};

    DynamicSimulation(json inutFile);

    TPZGeoMesh* GenerateGeoMesh();

    // Creates 1D Mesh with nEls of equal size
    TPZGeoMesh* Generate1DGeoMesh(double length = 1.0, int nEls = 1);

    TPZCompMesh* CreateCompMesh();

    TPZCompMesh* CreateGeneralCompMesh();

    // True when the hybrid mesh is statically condensed (input "Simulation":{"Condensed"}). Set by CreateCompMesh().
    bool IsCondensed() const { return fCondensed; }

    TPZLinearAnalysis* SetAnalysis(RenumType renumtype = RenumType::ENone);

    void SetLoadFunction(LoadFunction load);

    void SetLoadFunctionBC(LoadFunctionBC load);

    void SetInitialDisplacement();
    
    void SetInitialVelocity();

    void SetCurrentTime(STATE time);

    void SetTimeStep(const REAL timeStep);

    void SetNumSteps(const REAL NSteps);

    void SetAssemblyMode(AssemblyMode mode, bool useMassBCPenalty = false); 

    void AssembleMatrices(bool compInitAcceleration = false);

    void Initialize();

    void SolveStaticProblem();

    void CalculateEffSystem();

    void CalculateInitialAcceleration();

    void CalculateEquilibrium(TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    void CalculatePredictions(TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    void CorrectPredictions(TPZFMatrix<STATE> &a_next, TPZFMatrix<STATE> &v_next, TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred);

    void NewmarkMethod();

    void GenerateOutFile(const std::string& filename = "SimulationResults");

    void SaveResults();
    
    void PostProcessTimeStep(int dimToPost, int step);

    // ---------------- Full solution vectors ----------------
    // Full vector = fCmesh->Solution(): all equations, the global ones (lambda, r) first, then the condensed ones (u, g).
    // When the mesh is condensed, fAnalysis->Solution() only holds the global equations (lambda, r).

    // Copies U into fCmesh->Solution() and transfers it to the atomic meshes (read by the material and the VTK output).
    void SetFullSolution(const TPZFMatrix<STATE> &U);

    // Copy of fCmesh->Solution(). Right after fAnalysis->Solve() it is the uncondensed solution.
    TPZFMatrix<STATE> GetFullSolution() const;

    // For each full equation: give its atomic space (hybrid: 0 = lambda, 1 = u, 2 = g, 3 = r; -1 = none) and whether it is condensed
    void EquationSpaceMap(TPZVec<int> &space, TPZVec<int> &condensed) const;

    // max |U_i| over the equations of each atomic space (one entry per atomic space)
    TPZManVector<REAL, 4> NormBySpace(const TPZFMatrix<STATE> &U) const;

    // ---------------- Initial conditions on the condensed system ----------------
    using InitialFunction = TPZDynamicHybridElasticity2D::ProjectionFunction;

    // Sets the assembly mode of every volume material (DebugStop if one is not a TPZDynamicHybridElasticity2D)
    void SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode mode);

    // u0(x): projected when "InitialConditionFunc" is true (H1 and condensed paths).
    // Set from the input block "InitialConditions":{"Displacement"} unless the driver sets it first.
    void SetInitialDisplacementFunction(InitialFunction u0) { fInitialDisplacementFunction = u0; }

    // v0(x): projected when set, otherwise v0 = 0 (H1 and condensed paths).
    // Set from the input block "InitialConditions":{"Velocity"} unless the driver sets it first.
    void SetInitialVelocityFunction(InitialFunction v0) { fInitialVelocityFunction = v0; }

    // Builds the initial displacement/velocity functions from the optional input block "InitialConditions"
    // (see InitialConditions.h). A function already set by the driver is kept. Needs the geometric mesh
    // (the default "Length" of "SineMode" is the x-extent of the mesh).
    void ReadInitialConditions();

    // H1 (non-hybrid) path: rho-weighted L2 projection of w onto the displacement space,
    // (M + P) w_h = int rho w phi + P w_D, with the Dirichlet values held by penalty (u_D(0) for a displacement,
    // 0 for a velocity). Load functions are evaluated at t = 0. Prints the mismatch between w and the Dirichlet
    // values on the Dirichlet boundaries. Returns the solution vector; ends with w_h loaded in the mesh and the
    // materials in EStiff mode.
    // Limitation: the elements keep the integration rule chosen when the mesh was built (order 2p). It integrates
    // the mass exactly, but not int rho w phi for a non-polynomial w (sine, Gaussian). The quadrature error has the
    // same order in h as the projection error for p = 1 (e.g. 4 linear elements, sine mode: 1.7e-7 at the nodes on
    // values ~1e-2). Refine the mesh, or raise the element rules before calling, when this matters.
    TPZFMatrix<STATE> ProjectFunctionH1(const InitialFunction &w, InitialConditions::ProjectionTarget target);

    // Condensed counterpart of Initialize(): full vectors U0 (with the physical lambda0), V0 and A0 in
    // fDisplacement, fVelocity and fAcceleration. Ends with U0 in the mesh and the materials in EStiff mode.
    void InitializeCondensed();

    const TPZFMatrix<STATE> &Displacement() const { return fDisplacement; }

    const TPZFMatrix<STATE> &Velocity() const { return fVelocity; }

    const TPZFMatrix<STATE> &Acceleration() const { return fAcceleration; }

    // ---------------- Condensed effective system: K + c0 M, c0 = 1/(beta dt^2) ----------------
    // Assembles the condensed effective matrix once (volume materials in EEffective mode) and factors it.
    // Each condensed element keeps its factored internal block, which AssembleResidual() reuses at every time step.
    void SetupCondensedEffectiveSystem();

    // DebugStop if the solver no longer holds the factored matrix of SetupCondensedEffectiveSystem 
    void CheckCondensedEffectiveSystem() const;

private:

    // Full (uncondensed) hybrid mesh: a0 and the physical lambda0 from the EInitialAcceleration assembly.
    // Lambda0 goes into fDisplacement, a0 (lambda slots zeroed) into fAcceleration. Ends with u0 in the mesh, EStiff mode.
    void CalculateInitialAccelerationHybrid();

    // Prints ||w - w_D|| on the Dirichlet boundaries (types 0 and 3) and warns when it is not small
    // (w_D: u_D(0) for a displacement, 0 for a velocity; type 3: the constrained component w . dir)
    void CheckDirichletCompatibility(const InitialFunction &w, InitialConditions::ProjectionTarget target) const;

    // Solves the EProjection problem for w on all volume materials and returns the full solution vector
    TPZFMatrix<STATE> ProjectFunction(const InitialFunction &w, TPZDynamicHybridElasticity2D::ProjectionTarget target);

    // Condensed counterpart of CalculateEquilibrium: u_next (full vector) from the factored effective system,
    // with rhs f(t_{n+1}) + c0 M u_pred assembled by the elements 
    void CalculateEquilibriumCondensed(TPZFMatrix<STATE> &u_next, const TPZFMatrix<STATE> &u_pred);

    // Zeroes the multiplier slots (lambda and g) of a full vector: they have no velocity or acceleration
    void ZeroMultiplierSlots(TPZFMatrix<STATE> &U) const;

    json fInputFile;

    LoadFunction fLoadFunction;

    LoadFunctionBC fLoadFunctionBC;

    STATE fCurrentTime = 0.;

    REAL fDt = 0.; //time step

    int fNSteps = 0; //? Make it as (tf - ti) / dt

    REAL fBeta = 0.25;

    REAL fGamma = 0.5;

    // Hybrid mesh with static condensation and rigid-body spaces (global unknowns: lagrange multipliers + averages)
    bool fCondensed = false;

    // Initial displacement and velocity functions (condensed path, see InitializeCondensed)
    InitialFunction fInitialDisplacementFunction;

    InitialFunction fInitialVelocityFunction;

    // Condensed effective system (see SetupCondensedEffectiveSystem): the factored matrix and what it was built with
    TPZAutoPointer<TPZMatrix<STATE>> fCondensedEffMatrix;

    REAL fCondensedEffC0 = 0.;

    REAL fCondensedEffDt = 0.;

    STATE fCondensedEffFingerprint = 0.; // sum of squares of the stored entries after factoring

    // Static solution (H1 path): stored by SolveStaticProblem(), used as u0 by SetInitialDisplacement()
    TPZFMatrix<STATE> fStaticSolution;

    bool fStaticSolved = false;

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