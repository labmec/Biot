#include "DynamicProblem.h"
#include <limits>

#ifdef PZ_USING_MKL
#include "TPZSYSMPPardiso.h"
#endif
#include "TPZSYSMPMatrix.h"
#include "TPZElementMatrixT.h"
#include "TPZMultiphysicsInterfaceEl.h"
#include "TPZBndCondT.h"
#include "pzaxestools.h"
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <random>


// ========== Helpers (file scope) ==========

static bool SimulationFlag(const json &input, const char *key){
    if(!input.contains("Simulation")) return false;
    const json &sim = input.at("Simulation");
    if(!sim.contains(key)) return false;
    const json &val = sim.at(key);
    return val.is_boolean() ? val.get<bool>() : (val.get<int>() != 0);
}

static void ForEachStoredEntry(TPZMatrix<STATE> &mat, const std::function<void(int64_t, int64_t, STATE &)> &visit){
    if(auto *sym = dynamic_cast<TPZSYsmpMatrix<STATE> *>(&mat)){
        if(sym->IsDecomposed() != ENoDecompose) DebugStop();
        TPZVec<int64_t> &ia = sym->IA();
        TPZVec<int64_t> &ja = sym->JA();
        TPZVec<STATE> &a = sym->A();
        for(int64_t i = 0; i < sym->Rows(); i++){
            for(int64_t k = ia[i]; k < ia[i + 1]; k++) visit(i, ja[k], a[k]);
        }
        return;
    }
    auto *full = dynamic_cast<TPZFMatrix<STATE> *>(&mat);
    if(!full || full->IsDecomposed() != ENoDecompose) DebugStop();
    for(int64_t j = 0; j < full->Cols(); j++){
        for(int64_t i = 0; i < full->Rows(); i++) visit(i, j, (*full)(i, j));
    }
}


// ========== 1. Setup: meshes and analysis ==========

DynamicSimulation::DynamicSimulation(json inputFile){

    this->fInputFile = inputFile;
}

TPZGeoMesh* DynamicSimulation::GenerateGeoMesh(){

    std::string fTestName = fInputFile["MeshName"];
    std::string fMeshDirectory = fInputFile["MeshDirectory"];

    TPZGmshReader GeometryFine;
    TPZGeoMesh *gmesh;
    REAL l = 1.0;
    GeometryFine.SetCharacteristiclength(l);

    TPZManVector<std::map<std::string,int>,4> dim_name_and_physical_tag(4);

    int dim = fInputFile["Dimension"];

    for(auto& domain : fInputFile["DomainData"]){
        if(domain.find("Name") == domain.end()) DebugStop();
        dim_name_and_physical_tag[dim][domain["Name"]] = domain["matId"];
        int layId = domain["matId"];
        this->fVolElsIds.insert(layId);
    }

    for(auto& bc : fInputFile["BCs"]){
        if(bc.find("Name") == bc.end()) DebugStop();
        dim_name_and_physical_tag[bc["Dim"]][bc["Name"]] = bc["matId"];
        int bcId = bc["matId"];
        this->fBcElsIds.insert(bcId);
    }

    GeometryFine.SetDimNamePhysical(dim_name_and_physical_tag);
    gmesh = GeometryFine.GeometricGmshMesh(fMeshDirectory,nullptr,false);
    const std::string fMeshName = fTestName + "_GeoMesh";
    gmesh->SetName(fMeshName);

    this->fGmesh = gmesh;

    return fGmesh;
}

TPZGeoMesh* DynamicSimulation::Generate1DGeoMesh(double length, int nEls){

    enum MatIds{EMatId = 1, ELeft, ERight};

    TPZGeoMesh *gmesh = new TPZGeoMesh;

    int nNodes = nEls + 1;
    double h = length/nEls;
    gmesh->NodeVec().Resize(nNodes);

    TPZManVector<TPZManVector<REAL, 3>, 100> coords(nNodes);
    TPZManVector<REAL, 3> coord(3, 0.0);
    for(int n = 0; n < nNodes; n++){
        coord[0] = h*n;
        coords[n] = coord;

        gmesh->NodeVec()[n].Initialize(n, coord, *gmesh);
    }

    TPZManVector<int64_t,4> nodeIndexes(2);
    for(int64_t el = 0; el < nEls; el++){
        nodeIndexes[0] = el;
        nodeIndexes[1] = el + 1;
        int64_t gelIndex;
        TPZGeoEl *gel = gmesh->CreateGeoElement(EOned, nodeIndexes, EMatId, gelIndex);
        if(el == 0) gel->CreateBCGeoEl(0,ELeft);
        if(el == (nEls-1)) gel->CreateBCGeoEl(1,ERight);
    }

    fVolElsIds.insert(EMatId);
    fBcElsIds.insert(ELeft);
    fBcElsIds.insert(ERight);

    gmesh->SetDimension(1);
    gmesh->BuildConnectivity();

    std::string fTestName = fInputFile["MeshName"];
    const std::string fMeshName = fTestName + "_GeoMesh";
    gmesh->SetName(fMeshName);

    fGmesh = gmesh;

    return gmesh;
}

TPZCompMesh* DynamicSimulation::CreateCompMesh(){

    std::string fTestName = fInputFile["MeshName"];
    int fHybridType = fInputFile["Simulation"]["ApproximationType"];
    int pOrder = fInputFile["Simulation"]["pOrder"];
    int internalOrder = fInputFile["Simulation"]["internalOrder"];
    bool condensedInput = SimulationFlag(fInputFile, "Condensed");

    std::set<int> layerIds;
    std::map<int,REAL> Elas;
    std::map<int,REAL> nu;
    std::map<int,REAL> rho;

    std::map<int,TPZManVector<double, 3>> preStress;
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs;
    std::map<int,int> bcHyb;
    std::map<int,int> bcTypes;
    std::map<int,TPZFMatrix<REAL>> bcValues1;
    std::map<int,TPZManVector<STATE, 2>> bcValues2;
    TPZFMatrix<STATE> bcValueMat(2,2,1.0);
    TPZManVector<STATE, 2>  bcValueVec = {0.0, 0.0};

    for(auto& layer : fInputFile["DomainData"]){
        if(layer.find("Name") == layer.end()) DebugStop();
        int layId = layer["matId"];
        layerIds.insert(layId);
        Elas[layer["matId"]] = layer["Young"];
        nu[layer["matId"]] = layer["Poisson"];
        rho[layer["matId"]] = layer["Density"];
        preStressVec[0] = layer["PreStress"][0];
        preStressVec[1] = layer["PreStress"][1];
        preStressVec[2] = layer["PreStress"][2];
        preStress[layer["matId"]] = preStressVec;
    }

    for(auto& bc : fInputFile["BCs"]){
        if(bc.find("Name") == bc.end()) DebugStop();
        int bcId = bc["matId"];
        bcIds.insert(bcId);
        bcForcingFuncs[bc["matId"]] = bc["ForcingFunction"];
        bcHyb[bc["matId"]] = bc["HybridizeBC"];
        bcTypes[bc["matId"]] = bc["Type"];
        bcValueVec[0] = bc["Value2"][0];
        bcValueVec[1] = bc["Value2"][1];
        bcValues2[bc["matId"]] = bcValueVec;
        if(bc.find("Value1") != bc.end()){
            bcValueMat(0,0) = bc["Value1"][0][0];
            bcValueMat(0,1) = bc["Value1"][0][1];
            bcValueMat(1,0) = bc["Value1"][1][0];
            bcValueMat(1,1) = bc["Value1"][1][1];
            bcValues1[bc["matId"]] = bcValueMat;
        }
    }

    this->fCondensed = condensedInput && fHybridType;

    TPZH1ApproxCreator approxCreator(fGmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(fHybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard);
        approxCreator.SetHybridizeBoundary();
        approxCreator.SetShouldCondense(fCondensed);
    }
    else {
        approxCreator.SetHybridType(HybridizationType::ENone);
        approxCreator.SetShouldCondense(false);
    }
    approxCreator.IsRigidBodySpaces() = fCondensed;
    approxCreator.SetDefaultOrder(pOrder);
    approxCreator.SetExtraInternalOrder(internalOrder);

    STATE pp = fInputFile["InSitu_Stress"]["Pore-Pressure"];
    STATE fxf = fInputFile["InSitu_Stress"]["Sigma_H"];
    STATE fyf = fInputFile["InSitu_Stress"]["Sigma_v"];

    const int planestress = SimulationFlag(fInputFile, "PlaneStrain") ? 0 : 1;

    auto LoadFunc = [this](const TPZVec<REAL> &x, TPZVec<STATE> &res)
    {
        if(fLoadFunction)
            fLoadFunction(x, fCurrentTime, res);
    };

    auto LoadFuncBC = [this](const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal)
    {
        if(fLoadFunctionBC)
            fLoadFunctionBC(loc, fCurrentTime, rhsVal, matVal);
    };

    const bool lumpedMass = SimulationFlag(fInputFile, "LumpedMass");
    if(lumpedMass && fHybridType){
        PZError << "CreateCompMesh: \"LumpedMass\" is only implemented for the H1 materials (ApproximationType = 0)\n";
        DebugStop();
    }

    TPZElasticity2D *matLayer = nullptr;
    for(int layId : layerIds){
        if(fHybridType) {
            matLayer = new TPZDynamicHybridElasticity2D(layId, Elas[layId], nu[layId], rho[layId], fxf, fyf, pp, planestress);
        }
        else {
            auto *matH1 = new TPZDynamicElasticity2D(layId, Elas[layId], nu[layId], rho[layId], fxf, fyf, pp, planestress);
            matH1->SetLumpedMass(lumpedMass);
            matLayer = matH1;
        }
        matLayer->SetPreStress(preStress[layId][0], preStress[layId][1], preStress[layId][2], 0.0);
        if(fLoadFunction){
            matLayer->SetForcingFunction(LoadFunc, 0);
        }
        approxCreator.InsertMaterialObject(matLayer);
    }

    for(int bcId : bcIds){
        TPZFMatrix<STATE> val1(2, 2, 0.0);
        TPZVec<STATE> val2(2, 0.0);

        auto it1 = bcValues1.find(bcId);
        if (it1 != bcValues1.end()) val1 = it1->second;

        auto it2 = bcValues2.find(bcId);
        if (it2 != bcValues2.end()) val2 = it2->second;

        TPZBndCondT<STATE> *bcDomain = matLayer->CreateBC(matLayer, bcId, bcTypes[bcId], val1, val2);
        if(bcForcingFuncs[bcId]) {
            bcDomain->SetForcingFunctionBC(LoadFuncBC, 0);
            matLayer->SetLoadFunctionBC();
        }
        approxCreator.InsertMaterialObject(bcDomain, bcHyb[bcId]);
    }

    TPZCompMesh *cmesh;

    if(fHybridType){
        cmesh = approxCreator.CreateApproximationSpace();
    }
    else{
        cmesh = approxCreator.CreateClassicH1ApproximationSpace();
    }

    int64_t nCondensedEls = 0;
    if(fCondensed){
        for(TPZCompEl *cel : cmesh->ElementVec()){
            auto *cond = dynamic_cast<TPZCondensedCompElT<STATE> *>(cel);
            if(!cond) continue;
            if(cond->Matrix().Dim0() + cond->Matrix().Dim1() == 0 ||
               cond->Matrix().K00()->Rows() != cond->Matrix().Dim0()) DebugStop();
            cond->SetKeepMatrix(true);
            nCondensedEls++;
        }
        if(nCondensedEls == 0) DebugStop();
    }

    {
        constexpr int avSolLagrangeLevel = 4;
        int64_t neqAverages = 0, neqOthers = 0;
        for(int64_t ic = 0; ic < cmesh->NConnects(); ic++){
            TPZConnect &c = cmesh->ConnectVec()[ic];
            if(c.HasDependency() || c.IsCondensed() || !c.NElConnected() || c.SequenceNumber() < 0) continue;
            const int64_t ndof = c.NShape() * c.NState();
            if(c.LagrangeMultiplier() == avSolLagrangeLevel) neqAverages += ndof;
            else neqOthers += ndof;
        }
        std::cout << "\n---------------- Computational mesh ----------------\n";
        std::cout << "Condensed system          : " << (fCondensed ? "yes" : "no") << "\n";
        std::cout << "Condensed elements        : " << nCondensedEls << " (KeepMatrix on)\n";
        std::cout << "Global equations          : " << cmesh->NEquations() << "\n";
        if(fCondensed){
            std::cout << "  - averages (rigid body) : " << neqAverages << "\n";
            std::cout << "  - multipliers / others  : " << neqOthers << "\n";
        }
        std::cout << "All equations (full sol.) : " << cmesh->Solution().Rows() << "\n";
        std::cout << "----------------------------------------------------\n\n";
    }

    const std::string fMeshName = fTestName + "_CompMesh";
    cmesh->SetName(fMeshName);

    this->fCmesh = cmesh;

    return fCmesh;
}

TPZCompMesh* DynamicSimulation::CreateGeneralCompMesh(){

    TPZCompMesh* cmesh = new TPZCompMesh(fGmesh);

    std::string fTestName = fInputFile["MeshName"];
    int fHybridType = fInputFile["Simulation"]["ApproximationType"];
    int Dim = fInputFile["Dimension"];
    int pOrder = fInputFile["Simulation"]["pOrder"];
    int internalOrder = fInputFile["Simulation"]["internalOrder"];

    std::set<int> volIds;
    std::map<int,REAL> Elas;
    std::map<int,REAL> nu;
    std::map<int,REAL> rho;
    std::map<int,REAL> Section;

    std::map<int,TPZManVector<double, 3>> preStress;
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs;
    std::map<int,int> bcHyb;
    std::map<int,int> bcTypes;
    std::map<int,TPZFMatrix<REAL>> bcValues1;
    std::map<int,TPZManVector<STATE, 2>> bcValues2;
    TPZFMatrix<STATE> bcValueMat(2,2,1.0);
    TPZManVector<STATE, 2>  bcValueVec = {0.0, 0.0};

    for(auto& layer : fInputFile["DomainData"]){
        if(layer.find("Name") == layer.end()) DebugStop();
        int layId = layer["matId"];
        volIds.insert(layId);
        Elas[layer["matId"]] = layer["Young"];
        nu[layer["matId"]] = layer["Poisson"];
        rho[layer["matId"]] = layer["Density"];
        if(layer.find("SectionArea") != layer.end())
            Section[layer["matId"]] = layer["SectionArea"];
        preStressVec[0] = layer["PreStress"][0];
        preStress[layer["matId"]] = preStressVec;
    }

    for(auto& bc : fInputFile["BCs"]){
        if(bc.find("Name") == bc.end()) DebugStop();
        int bcId = bc["matId"];
        bcIds.insert(bcId);
        bcForcingFuncs[bc["matId"]] = bc["ForcingFunction"];
        bcHyb[bc["matId"]] = bc["HybridizeBC"];
        bcTypes[bc["matId"]] = bc["Type"];
        bcValueVec[0] = bc["Value2"][0];
        bcValueVec[1] = bc["Value2"][1];
        bcValues2[bc["matId"]] = bcValueVec;
        if(bc.find("Value1") != bc.end()){
            bcValueMat(0,0) = bc["Value1"][0][0];
            bcValueMat(0,1) = bc["Value1"][0][1];
            bcValueMat(1,0) = bc["Value1"][1][0];
            bcValueMat(1,1) = bc["Value1"][1][1];
            bcValues1[bc["matId"]] = bcValueMat;
        }
    }

    STATE pp = 0.0;
    STATE fxf = 0.0;
    STATE fyf = 0.0;

    const int planestress = SimulationFlag(fInputFile, "PlaneStrain") ? 0 : 1;

    auto LoadFunc = [this](const TPZVec<REAL> &x, TPZVec<STATE> &res)
    {
        if(fLoadFunction)
            fLoadFunction(x, fCurrentTime, res);
    };

    auto LoadFuncBC = [this](const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal)
    {
        if(fLoadFunctionBC)
            fLoadFunctionBC(loc, fCurrentTime, rhsVal, matVal);
    };

    bool anyBCLoadFunc = false;
    for(auto &it : bcForcingFuncs) if(it.second) anyBCLoadFunc = true;

    const bool lumpedMass = SimulationFlag(fInputFile, "LumpedMass");
    if(lumpedMass && fHybridType){
        PZError << "CreateGeneralCompMesh: \"LumpedMass\" is only implemented for the H1 materials (ApproximationType = 0)\n";
        DebugStop();
    }

    TPZMaterialT<STATE> *matLayer = nullptr;
    for(int volId : volIds){
        auto configure = [&](auto *mat, bool bcLoadFunc = false) {
            mat->SetPreStress(preStress[volId][0], preStress[volId][1], preStress[volId][2], 0.0);
            if (bcLoadFunc) mat->SetLoadFunctionBC();
            return mat;
        };
        if(fHybridType) {
            matLayer = configure(new TPZDynamicHybridElasticity2D(volId, Elas[volId], nu[volId], rho[volId], fxf, fyf, pp, planestress));
        }
        else {
            if (Dim == 1) {
                auto *mat1D = configure(new TPZDynamicElasticity1D(volId, Elas[volId], Section.at(volId), rho[volId], fxf), anyBCLoadFunc);
                mat1D->SetLumpedMass(lumpedMass);
                matLayer = mat1D;
            }
            else if (Dim == 2) {
                auto *mat2D = configure(new TPZDynamicElasticity2D(volId, Elas[volId], nu[volId], rho[volId], fxf, fyf, pp, planestress));
                mat2D->SetLumpedMass(lumpedMass);
                matLayer = mat2D;
            }
        }
        if(fLoadFunction){
            matLayer->SetForcingFunction(LoadFunc, 0);
        }
        cmesh->InsertMaterialObject(matLayer);
    }

    for(int bcId : bcIds){
        TPZFMatrix<STATE> val1(2, 2, 0.0);
        TPZVec<STATE> val2(2, 0.0);

        auto it1 = bcValues1.find(bcId);
        if (it1 != bcValues1.end()) val1 = it1->second;

        auto it2 = bcValues2.find(bcId);
        if (it2 != bcValues2.end()) val2 = it2->second;

        TPZBndCondT<STATE> *bcDomain = matLayer->CreateBC(matLayer, bcId, bcTypes[bcId], val1, val2);
        if(bcForcingFuncs[bcId]) {
            bcDomain->SetForcingFunctionBC(LoadFuncBC, 0);
        }
        cmesh->InsertMaterialObject(bcDomain);
    }

    cmesh->ApproxSpace().SetAllCreateFunctionsContinuous();
    cmesh->SetDefaultOrder(pOrder + internalOrder);
    cmesh->AutoBuild(volIds);
    cmesh->AutoBuild(bcIds);

    const std::string fMeshName = fTestName + "_CompMesh";
    cmesh->SetName(fMeshName);

    this->fCmesh = cmesh;

    return fCmesh;
}

TPZLinearAnalysis* DynamicSimulation::SetAnalysis(RenumType renumtype){

    TPZLinearAnalysis *an = new TPZLinearAnalysis(fCmesh, renumtype);

    #ifdef PZ_USING_MKL
    TPZSSpStructMatrix<STATE> matMixed(fCmesh);
    #else
    TPZFStructMatrix<STATE> matMixed(fCmesh);
    #endif
    matMixed.SetNumThreads(4);
    an->SetStructuralMatrix(matMixed);

    TPZStepSolver<STATE> step;
    step.SetDirect(ELU);
    an->SetSolver(step);

    this->fAnalysis = an;

    return fAnalysis;
}


// ========== 2. Problem data ==========

void DynamicSimulation::SetLoadFunction(LoadFunction load) {

    this->fLoadFunction = load;
}

void DynamicSimulation::SetLoadFunctionBC(LoadFunctionBC load) {

    this->fLoadFunctionBC = load;
}

void DynamicSimulation::SetCurrentTime(STATE time) {

    this->fCurrentTime = time;
}

void DynamicSimulation::SetTimeStep(const REAL timeStep) {

    this->fDt = timeStep;
}

void DynamicSimulation::SetNumSteps(const REAL NSteps) {

    this->fNSteps = NSteps;
}


// ========== 3. Static problem ==========

void DynamicSimulation::SolveStaticProblem(){

    if (SimulationFlag(fInputFile, "SolveStaticProblem")){
        const bool isH1 = (fInputFile["Simulation"]["ApproximationType"] == 0);
        const STATE savedTime = fCurrentTime;
        if(isH1){
            fCurrentTime = 0.;
            fAnalysis->MatrixSolver<STATE>().ResetMatrix();
        }
        SetAssemblyMode(AssemblyMode::EStiff);
        fAnalysis->Assemble();
        if(IsFullHybrid()) ConfigureSaddlePointSolver(*fAnalysis->MatrixSolver<STATE>().Matrix());
        fAnalysis->Solve();
        if(IsFullHybrid()) CheckSaddlePointFactorization(*fAnalysis->MatrixSolver<STATE>().Matrix(), "static problem");
        fAnalysis->LoadSolution();
        if(isH1){
            fStaticSolution = fAnalysis->Solution();
            fStaticSolved = true;
            fCurrentTime = savedTime;
        }
        std::string fSimulationName = fInputFile["MeshName"];
        const std::string plotfile = fSimulationName + "_Static";
        const int vtkRes = fInputFile["Resolution"];
        TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
        if(fInputFile["Dimension"] == 1){
            fields.clear();
            fields = {"Displacement", "Strain", "Stress"};
        }
        auto vtk = TPZVTKGenerator(fCmesh, fields, plotfile, vtkRes, 2);
        vtk.SetNThreads(0);
        vtk.Do();
    }
    else{
        return;
    }
}


// ========== 4. Newmark: initial state (H1 and full hybrid) ==========

void DynamicSimulation::Initialize(){

    if(fCondensed){
        PZError << "Initialize: the Newmark scheme is not available on the condensed system "
                << "(use the RK4 path: AssembleCondensedMeanSystem, BuildRK4Matrices, CalculateInitialCondition)\n";
        DebugStop();
    }

    if (fNSteps == 0) fNSteps = fInputFile["Simulation"]["NumSteps"];
    if (fDt == 0.0) fDt = fInputFile["Simulation"]["TimeStep"];
    SetInitialDisplacement();
    SetInitialVelocity();
    this->fCurrentTime = 0.0;
    CalculateInitialAcceleration();
    CalculateEffSystem();
    GenerateOutFile();
    fVtkSeries["files"] = json::array();
    if(fExactSolution && fInputFile["Dimension"] != 1){
        std::cout << "Note: the VTK error fields (ErrorEnergy, ErrorL2) are only computed in 1D; skipped\n";
    }
}

void DynamicSimulation::SetInitialDisplacement(){

    const int approxType = fInputFile["Simulation"]["ApproximationType"];
    const bool useFunction = SimulationFlag(fInputFile, "InitialConditionFunc");
    const bool useStatic = SimulationFlag(fInputFile, "SolveStaticProblem");

    if(useFunction && useStatic){
        PZError << "SetInitialDisplacement: \"InitialConditionFunc\" and \"SolveStaticProblem\" are both true; "
                << "choose one initial displacement (function or static solution)\n";
        DebugStop();
    }
    if(useFunction && !fInitialDisplacementFunction){
        PZError << "SetInitialDisplacement: \"InitialConditionFunc\" is true but no initial displacement was given "
                << "(call SetInitialDisplacementFunction before Initialize)\n";
        DebugStop();
    }

    if(approxType != 0){
        if(useFunction){
            fDisplacement = ProjectFunction(fInitialDisplacementFunction, TPZDynamicHybridElasticity2D::ProjectionTarget::EDisplacement);
            return;
        }
        fDisplacement = fAnalysis->Solution();
        if(!useStatic) fDisplacement.Zero();
        return;
    }

    if(useFunction){
        std::string projType = "Element";
        const json &sim = fInputFile["Simulation"];
        if(sim.contains("ProjectionType")) projType = sim.at("ProjectionType").get<std::string>();
        if(projType == "Global"){
            L2Projection(fInitialDisplacementFunction);
        }
        else if(projType == "Element"){
            fDisplacement = ProjectFunctionH1(fInitialDisplacementFunction, ProjectionTarget::EDisplacement);
        }
        else{
            PZError << "SetInitialDisplacement: unknown \"ProjectionType\" \"" << projType << "\" (valid: Element, Global)\n";
            DebugStop();
        }
    }
    else if(useStatic){
        if(!fStaticSolved){
            PZError << "SetInitialDisplacement: \"SolveStaticProblem\" is true but SolveStaticProblem() was not called "
                    << "before Initialize()\n";
            DebugStop();
        }
        fDisplacement = fStaticSolution;
    }
    else{
        fDisplacement = fAnalysis->Solution();
        fDisplacement.Zero();
    }
}

void DynamicSimulation::SetInitialVelocity(){

    const int approxType = fInputFile["Simulation"]["ApproximationType"];

    if(approxType == 0 && fInitialVelocityFunction){
        this->fVelocity = ProjectFunctionH1(fInitialVelocityFunction, ProjectionTarget::EVelocity);
        return;
    }
    if(approxType != 0 && fInitialVelocityFunction){
        this->fVelocity = ProjectFunction(fInitialVelocityFunction, TPZDynamicHybridElasticity2D::ProjectionTarget::EVelocity);
        ZeroMultiplierSlots(fVelocity);
        return;
    }
    this->fVelocity = fAnalysis->Solution();
    fVelocity.Zero();
}

TPZFMatrix<STATE> DynamicSimulation::ProjectFunctionH1(const InitialFunction &w, ProjectionTarget target){

    if(!w) DebugStop();
    if(!fCmesh || !fAnalysis) DebugStop();

    auto setMode = [this, target](bool projection, const InitialFunction &func){
        for(int Id : fVolElsIds){
            TPZMaterial *material = fCmesh->FindMaterial(Id);
            auto apply = [&](auto *mat){
                using Mat = std::remove_pointer_t<decltype(mat)>;
                mat->SetProjectionFunction(func, target);
                mat->SetAssemblyMode(projection ? Mat::AssemblyMode::EProjection : Mat::AssemblyMode::EStiff);
            };
            if(auto *mat1D = dynamic_cast<TPZDynamicElasticity1D *>(material)) apply(mat1D);
            else if(auto *mat2D = dynamic_cast<TPZDynamicElasticity2D *>(material)) apply(mat2D);
            else{
                PZError << "ProjectFunctionH1: volume material " << Id << " is not an H1 dynamic material (1D or 2D)\n";
                DebugStop();
            }
        }
    };
    setMode(true, w);

    const STATE savedTime = fCurrentTime;
    fCurrentTime = 0.;

    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    fAnalysis->Solve();
    fAnalysis->LoadSolution();
    TPZFMatrix<STATE> W = fAnalysis->Solution();

    fCurrentTime = savedTime;
    setMode(false, InitialFunction());
    return W;
}

void DynamicSimulation::L2Projection(const InitialFunction &w, int intOrder){

    if(!w) DebugStop();
    if(!fCmesh || !fAnalysis) DebugStop();
    if(fInputFile["Simulation"]["ApproximationType"] != 0){
        PZError << "L2Projection: only implemented for the H1 path (ApproximationType = 0)\n";
        DebugStop();
    }

    auto massDensity = [](TPZMaterial *material) -> STATE {
        if(auto *mat1D = dynamic_cast<TPZDynamicElasticity1D *>(material)) return mat1D->MassDensity();
        if(auto *mat2D = dynamic_cast<TPZDynamicElasticity2D *>(material)) return mat2D->MassDensity();
        PZError << "L2Projection: volume material " << material->Id() << " is not an H1 dynamic material (1D or 2D)\n";
        DebugStop();
        return 0.;
    };

    TPZAutoPointer<TPZStructMatrix> strmat = fAnalysis->StructMatrix();
    const TPZEquationFilter &filter = strmat->EquationFilter();
    TPZMatrix<STATE> *globMat = dynamic_cast<TPZMatrix<STATE> *>(strmat->Create());
    if(!globMat) DebugStop();
    TPZAutoPointer<TPZBaseMatrix> globMatPtr(globMat);
    const int64_t neqActive = filter.NActiveEquations();
    if(globMat->Rows() != neqActive) DebugStop();
    TPZFMatrix<STATE> globRhs(neqActive, 1, 0.);

    const STATE savedTime = fCurrentTime;
    fCurrentTime = 0.;

    for(TPZCompEl *cel : fCmesh->ElementVec()){
        if(!cel) continue;
        auto *intel = dynamic_cast<TPZInterpolationSpace *>(cel);
        if(!intel){
            PZError << "L2Projection: element " << cel->Index() << " is not an H1 interpolated element\n";
            DebugStop();
        }
        TPZMaterial *material = cel->Material();
        if(!material) DebugStop();
        if(intel->NConnects() == 0) continue;

        const bool isVolume = (fVolElsIds.find(material->Id()) != fVolElsIds.end());
        auto *bc = dynamic_cast<TPZBndCondT<STATE> *>(material);
        if(!isVolume && !bc) continue;

        const int dim = fCmesh->Dimension();
        if(bc && bc->Type() != 0 && !(dim == 2 && bc->Type() == 3)) continue;

        const int nstate = material->NStateVariables();
        const STATE rho = isVolume ? massDensity(material) : 0.;
        const STATE bigNumber = bc ? bc->Material()->BigNumber() : 0.;

        TPZElementMatrixT<STATE> ek(fCmesh, TPZElementMatrix::EK), ef(fCmesh, TPZElementMatrix::EF);
        intel->InitializeElementMatrix(ek, ef);

        TPZMaterialDataT<STATE> data;
        intel->InitMaterialData(data);
        data.p = intel->MaxOrder();

        TPZAutoPointer<TPZIntPoints> intrule = intel->GetIntegrationRule().Clone();
        if(isVolume && intOrder >= 0){
            TPZManVector<int, 3> order(cel->Dimension(), intOrder);
            intrule->SetOrder(order);
        }

        TPZManVector<REAL, 3> qsi(cel->Dimension(), 0.);
        TPZManVector<STATE, 3> val(3, 0.);
        TPZFNMatrix<9, STATE> dummy(3, 3, 0.);
        REAL weight = 0.;
        const int npoints = intrule->NPoints();
        for(int ip = 0; ip < npoints; ip++){
            intrule->Point(ip, qsi, weight);
            data.intLocPtIndex = ip;
            intel->ComputeRequiredData(data, qsi);
            weight *= std::fabs(data.detjac);
            const TPZFMatrix<REAL> &phi = data.phi;
            const int64_t nshape = phi.Rows();

            if(isVolume){
                val.Fill(0.);
                w(data.x, val);
                for(int64_t i = 0; i < nshape; i++){
                    for(int s = 0; s < nstate; s++){
                        ef.fMat(nstate*i + s, 0) += weight * rho * val[s] * phi(i, 0);
                    }
                    for(int64_t j = 0; j < nshape; j++){
                        const STATE mij = weight * rho * phi(i, 0) * phi(j, 0);
                        for(int s = 0; s < nstate; s++) ek.fMat(nstate*i + s, nstate*j + s) += mij;
                    }
                }
                continue;
            }

            if(bc->Type() == 0){
                val.Fill(0.);
                if(bc->HasForcingFunctionBC()){
                    dummy.Zero();
                    bc->ForcingFunctionBC()(data.x, val, dummy);
                }
                else{
                    for(int s = 0; s < nstate; s++) val[s] = bc->Val2()[s];
                }
                for(int64_t i = 0; i < nshape; i++){
                    for(int s = 0; s < nstate; s++){
                        ef.fMat(nstate*i + s, 0) += bigNumber * val[s] * phi(i, 0) * weight;
                    }
                    for(int64_t j = 0; j < nshape; j++){
                        const STATE pij = bigNumber * phi(i, 0) * phi(j, 0) * weight;
                        for(int s = 0; s < nstate; s++) ek.fMat(nstate*i + s, nstate*j + s) += pij;
                    }
                }
            }
            else{
                const auto &dir = bc->Val2();
                for(int64_t i = 0; i < nshape; i++){
                    for(int64_t j = 0; j < nshape; j++){
                        const STATE pij = bigNumber * phi(i, 0) * phi(j, 0) * weight;
                        for(int a = 0; a < nstate; a++){
                            for(int b = 0; b < nstate; b++){
                                ek.fMat(nstate*i + a, nstate*j + b) += pij * dir[a] * dir[b];
                            }
                        }
                    }
                }
            }
        }

        if(!ek.HasDependency()){
            ek.ComputeDestinationIndices();
            filter.Filter(ek.fSourceIndex, ek.fDestinationIndex);
            globMat->AddKel(ek.fMat, ek.fSourceIndex, ek.fDestinationIndex);
            globRhs.AddFel(ef.fMat, ek.fSourceIndex, ek.fDestinationIndex);
        }
        else{
            ek.ApplyConstraints();
            ef.ApplyConstraints();
            ek.ComputeDestinationIndices();
            filter.Filter(ek.fSourceIndex, ek.fDestinationIndex);
            globMat->AddKel(ek.fConstrMat, ek.fSourceIndex, ek.fDestinationIndex);
            globRhs.AddFel(ef.fConstrMat, ek.fSourceIndex, ek.fDestinationIndex);
        }
    }

    fCurrentTime = savedTime;

    TPZStepSolver<STATE> solver;
    solver.SetMatrix(globMatPtr);
    solver.SetDirect(ECholesky);
    TPZFMatrix<STATE> u0Active(neqActive, 1, 0.);
    solver.Solve(globRhs, u0Active);

    if(filter.IsActive()){
        fDisplacement.Redim(fCmesh->NEquations(), 1);
        filter.Scatter(u0Active, fDisplacement);
    }
    else{
        fDisplacement = u0Active;
    }
}

TPZFMatrix<STATE> DynamicSimulation::ProjectFunction(const InitialFunction &w, TPZDynamicHybridElasticity2D::ProjectionTarget target){

    if(!w) DebugStop();
    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        if(!matVol) DebugStop();
        matVol->SetProjectionFunction(w, target);
    }
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EProjection);
    const STATE savedTime = fCurrentTime;
    fCurrentTime = 0.;
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    if(IsFullHybrid()) ConfigureSaddlePointSolver(*fAnalysis->MatrixSolver<STATE>().Matrix());
    fAnalysis->Solve();
    if(IsFullHybrid()) CheckSaddlePointFactorization(*fAnalysis->MatrixSolver<STATE>().Matrix(),
        target == TPZDynamicHybridElasticity2D::ProjectionTarget::EDisplacement ? "projection of u0" : "projection of v0");
    TPZFMatrix<STATE> W = GetFullSolution();

    fCurrentTime = savedTime;
    for(int Id : fVolElsIds){
        dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id))->SetProjectionFunction(InitialFunction(), target);
    }
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
    return W;
}

void DynamicSimulation::CalculateInitialAcceleration(){

    int fHybridType = fInputFile["Simulation"]["ApproximationType"];
    if(fHybridType){
        CalculateInitialAccelerationHybrid();
        return;
    }

    TPZFMatrix<STATE> Ku = fDisplacement;
    Ku.Zero();
    TPZFMatrix<STATE> Cv;

    AssembleMatrices(true);

    fStiffMatrix->Multiply(fDisplacement, Ku);

    fAnalysis->Rhs() = fLoadVector - Ku;

    fAnalysis->Solve();
    fAnalysis->LoadSolution();
    this->fAcceleration = fAnalysis->Solution();

    const bool staticStart = SimulationFlag(fInputFile, "SolveStaticProblem") && !SimulationFlag(fInputFile, "InitialConditionFunc");
    if(staticStart){
        auto maxAbs = [](const TPZFMatrix<STATE> &v){
            REAL m = 0.;
            for(int64_t i = 0; i < v.Rows(); i++) m = std::max(m, (REAL)std::abs(v.GetVal(i, 0)));
            return m;
        };
        fAnalysis->Rhs() = fLoadVector;
        fAnalysis->Solve();
        const REAL a0 = maxAbs(fAcceleration);
        const REAL aRef = maxAbs(fAnalysis->Solution());
        fAnalysis->LoadSolution(fAcceleration);
        std::cout << "Static initial state: max|a0| = " << a0 << " (max|M^-1 f| = " << aRef << ")\n";
        if(a0 > 1.e-8 * aRef){
            std::cout << "WARNING: the static initial state is not in equilibrium with the loads at t = 0\n";
        }
    }
}

void DynamicSimulation::CalculateInitialAccelerationHybrid(){

    if(fCondensed) DebugStop();

    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    constexpr int lambdaSpace = 0;
    const int64_t neq = space.size();
    if(fDisplacement.Rows() != neq) DebugStop();

    SetFullSolution(fDisplacement);
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EInitialAcceleration);
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    ConfigureSaddlePointSolver(*fAnalysis->MatrixSolver<STATE>().Matrix());
    fAnalysis->Solve();
    CheckSaddlePointFactorization(*fAnalysis->MatrixSolver<STATE>().Matrix(), "initial acceleration");
    TPZFMatrix<STATE> A0 = fAnalysis->Solution();
    if(A0.Rows() != neq) DebugStop();

    for(int64_t i = 0; i < neq; i++){
        if(space[i] != lambdaSpace) continue;
        fDisplacement(i, 0) = A0(i, 0);
        A0(i, 0) = 0.;
    }
    this->fAcceleration = A0;

    SetFullSolution(fDisplacement);
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
}


// ========== 5. Newmark: matrices and effective system ==========

void DynamicSimulation::SetAssemblyMode(AssemblyMode mode, bool useMassBCPenalty){

    for (int Id : fVolElsIds) {
        auto *material = fCmesh->FindMaterial(Id);
        if (auto *matVol = dynamic_cast<TPZDynamicElasticity1D *>(material)) {
            matVol->SetAssemblyMode(mode == AssemblyMode::EMass
                                ? TPZDynamicElasticity1D::AssemblyMode::EMass
                                : TPZDynamicElasticity1D::AssemblyMode::EStiff);
            matVol->SetUseMassBCPenalty(mode == AssemblyMode::EMass && useMassBCPenalty);
        }
        else if (auto *matVol = dynamic_cast<TPZDynamicElasticity2D *>(material)) {
            matVol->SetAssemblyMode(mode == AssemblyMode::EMass
                                ? TPZDynamicElasticity2D::AssemblyMode::EMass
                                : TPZDynamicElasticity2D::AssemblyMode::EStiff);
            matVol->SetUseMassBCPenalty(mode == AssemblyMode::EMass && useMassBCPenalty);
        }
        else if (auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(material)) {
            matVol->SetAssemblyMode(mode == AssemblyMode::EMass
                                ? TPZDynamicHybridElasticity2D::AssemblyMode::EMass
                                : TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
        }
        else {
            PZError << "SetAssemblyMode: missing or unsupported dynamic material with ID "
                    << Id << '\n';
            DebugStop();
        }
    }
}

void DynamicSimulation::AssembleMatrices(bool compInitAcceleration){

    int fHybridType = fInputFile["Simulation"]["ApproximationType"];
    std::vector<std::pair<TPZLagrangeMultiplierCS<STATE> *, STATE>> savedMultipliers;

    SetAssemblyMode(AssemblyMode::EStiff);
    if(fHybridType && compInitAcceleration){
        for (const auto &mat : fCmesh->MaterialVec()) {
            auto *interface = dynamic_cast<TPZLagrangeMultiplierCS<STATE> *>(mat.second);

            if (interface) {
                savedMultipliers.emplace_back(interface, interface->Multiplier());
                interface->SetMultiplier(0.);
            }
        }
    }
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    this->fStiffMatrix = fAnalysis->MatrixSolver<STATE>().Matrix()->Clone();
    this->fLoadVector = fAnalysis->Rhs();
    this->fDampMatrix = fStiffMatrix->Clone();
    this->fDampMatrix->Zero();

    for (const auto &matInt : savedMultipliers) {
        matInt.first->SetMultiplier(matInt.second);
    }

    savedMultipliers.clear();

    SetAssemblyMode(AssemblyMode::EMass, compInitAcceleration);
    if(fHybridType && !compInitAcceleration){
        for (const auto &mat : fCmesh->MaterialVec()) {
            auto *interface = dynamic_cast<TPZLagrangeMultiplierCS<STATE> *>(mat.second);

            if (interface) {
                savedMultipliers.emplace_back(interface, interface->Multiplier());
                interface->SetMultiplier(0.);
            }
        }
    }
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    this->fMassMatrix = fAnalysis->MatrixSolver<STATE>().Matrix()->Clone();

    for (const auto &matInt : savedMultipliers) {
        matInt.first->SetMultiplier(matInt.second);
    }

    SetAssemblyMode(AssemblyMode::EStiff);
}

void DynamicSimulation::CalculateEffSystem(){

    #ifdef PZ_USING_MKL
    using EffectiveMatrix = TPZSYsmpMatrixPardiso<STATE>;
    #else
    using EffectiveMatrix = TPZFMatrix<STATE>;
    #endif
    EffectiveMatrix resK;
    EffectiveMatrix resC;
    EffectiveMatrix resM;
    EffectiveMatrix resA;
    EffectiveMatrix resEff;

    AssembleMatrices();

    REAL mult = 1. / (fBeta * fDt * fDt);
    fMassMatrix->MultiplyByScalar(mult, resM);

    mult = fGamma / (fBeta * fDt);
    fDampMatrix->MultiplyByScalar(mult, resC);

    fStiffMatrix->MultiplyByScalar(1.0, resK);

    resK.Add(resM, resA);

    resA.Add(resC, resEff);

    this->fEffectiveSys = new EffectiveMatrix(resEff);
    if(IsFullHybrid()) ConfigureSaddlePointSolver(*fEffectiveSys);
    fEffectiveFactorizationChecked = false;
}


// ========== 6. Newmark: time loop ==========

void DynamicSimulation::NewmarkMethod(){

    if(!fCmesh || !fAnalysis) DebugStop();
    if(fCondensed){
        PZError << "NewmarkMethod: not available on the condensed system\n";
        DebugStop();
    }

    TPZFMatrix<STATE> u_pred = fDisplacement;
    TPZFMatrix<STATE> v_pred = fVelocity;
    TPZFMatrix<STATE> u_next = fDisplacement;
    TPZFMatrix<STATE> v_next = fVelocity;
    TPZFMatrix<STATE> a_next = fAcceleration;

    REAL dt = fDt;
    STATE t_next = fCurrentTime;

    SaveResults();
    PostProcessTimeStep(fInputFile["Dimension"], 0);

    const bool energyOn = SimulationFlag(fInputFile, "EnergyAnalysis");
    std::ofstream energyFile;
    STATE energy0 = 0., externalWork = 0.;
    TPZFMatrix<STATE> loadPrev;
    auto writeEnergy = [&](int step, STATE time){
        const EnergyValues e = ComputeEnergy(fDisplacement, fVelocity);
        const STATE total = e.kinetic + e.strain;
        if(step == 0) energy0 = total;
        const STATE balance = total - energy0 - externalWork;
        const STATE scale = std::max(std::abs(energy0), std::abs(externalWork));
        energyFile << std::setw(6) << step << ' ' << std::setw(14) << time << ' ' << std::setw(22) << e.kinetic << ' '
                   << std::setw(22) << e.strain << ' ' << std::setw(22) << total << ' ' << std::setw(22) << externalWork << ' '
                   << std::setw(22) << balance << ' ' << std::setw(22) << (scale > 0. ? balance/scale : balance);
        if(fExactSolution){
            const EnergyErrors err = ComputeEnergyError(fDisplacement, fVelocity, time);
            const STATE relErr = err.exactEnergy > 0. ? err.energyNorm / std::sqrt(err.exactEnergy) : err.energyNorm;
            energyFile << ' ' << std::setw(22) << err.exactEnergy << ' ' << std::setw(22) << err.energyNorm << ' '
                       << std::setw(22) << relErr << ' ' << std::setw(22) << err.l2Displacement;
        }
        energyFile << '\n';
    };
    if(energyOn){
        if(SimulationFlag(fInputFile, "LumpedMass")){
            std::cout << "WARNING: EnergyAnalysis integrates the consistent kinetic energy; with \"LumpedMass\" the balance is not exact\n";
        }
        const std::string energyName = fInputFile["MeshName"].get<std::string>() + "_Energy.txt";
        energyFile.open(energyName);
        energyFile << std::scientific << std::setprecision(14);
        energyFile << "# step time kinetic strain total(E) externalWork(W) balance(E-E0-W) balance/max(|E0|,|W|)";
        if(fExactSolution) energyFile << " exactEnergy errEnergyNorm errEnergyNorm/sqrt(exactEnergy) errL2Displacement";
        energyFile << "\n";
        loadPrev = fLoadVector;
        writeEnergy(0, fCurrentTime);
    }

    std::ofstream probeFile;
    const bool probesOn = SetupProbes();
    if(probesOn){
        const std::string probeName = fInputFile["MeshName"].get<std::string>() + "_Probes.txt";
        probeFile.open(probeName);
        probeFile << std::scientific << std::setprecision(14);
        const int nstate = fCmesh->FindMaterial(*fVolElsIds.begin())->NStateVariables();
        const char *comp[3] = {"x", "y", "z"};
        for(size_t ip = 0; ip < fProbes.size(); ip++){
            const Probe &probe = fProbes[ip];
            probeFile << "# probe " << ip << ": x = (" << probe.x[0] << ", " << probe.x[1] << ", " << probe.x[2] << ")\n";
        }
        probeFile << "# step time";
        for(size_t ip = 0; ip < fProbes.size(); ip++){
            for(const char *q : {"u", "v", "a"}){
                for(int s = 0; s < nstate; s++) probeFile << ' ' << q << ip << '_' << comp[s];
            }
            if(fExactSolution){
                for(const char *q : {"uExact", "vExact"}){
                    for(int s = 0; s < nstate; s++) probeFile << ' ' << q << ip << '_' << comp[s];
                }
            }
        }
        probeFile << "\n";
        WriteProbes(probeFile, 0, fCurrentTime);
    }

    std::ofstream nodeFile;
    const bool nodesOn = SetupNodes();
    if(nodesOn){
        const std::string nodeName = fInputFile["MeshName"].get<std::string>() + "_Nodes.txt";
        nodeFile.open(nodeName);
        nodeFile << std::scientific << std::setprecision(14);
        const int nstate = fCmesh->FindMaterial(*fVolElsIds.begin())->NStateVariables();
        const char *comp[3] = {"x", "y", "z"};
        for(size_t in = 0; in < fNodes.size(); in++){
            const Probe &node = fNodes[in];
            nodeFile << "# node " << in << ": x = (" << node.x[0] << ", " << node.x[1] << ", " << node.x[2] << ")\n";
        }
        nodeFile << "# step time";
        for(size_t in = 0; in < fNodes.size(); in++){
            for(int s = 0; s < nstate; s++) nodeFile << " u" << in << '_' << comp[s];
        }
        if(fExactSolution){
            for(size_t in = 0; in < fNodes.size(); in++){
                for(int s = 0; s < nstate; s++) nodeFile << " uExact" << in << '_' << comp[s];
            }
        }
        nodeFile << "\n";
        WriteNodes(nodeFile, 0, fCurrentTime);
    }

    std::ofstream balanceFile;
    if(fElementBalanceOn){
        SetupElementBalance();
        const std::string balanceName = fInputFile["MeshName"].get<std::string>() + "_ElementEnergy.txt";
        balanceFile.open(balanceName);
        balanceFile << std::scientific << std::setprecision(14);
        balanceFile << "# step time sumE_K sumW_f sumW_Gamma max|R_K| element(max) max|R_K|/E0 max|W_Gamma,K|"
                    << " max|W_K->F+W_K'->F| max|W_F,Dirichlet| max|W_K->F|"
                    << "   (R_K = dE_K - W_f,K - W_Gamma,K over the step ending at 'step'; E0 = sum E_K at step 0;"
                    << " W_K->F = work of K on face F; first two face columns should be round-off)";
        if(fExactFaceWork) balanceFile << "  then max|W_K<-F - W_ex,K<-F| max|W_ex,K<-F| (energy entering K through F against"
                                       << " the exact work, all interface elements)";
        balanceFile << "\n";
        loadPrev = fLoadVector;
    }

    for(int n = 0; n < fNSteps; n++){

        t_next = (n + 1)*dt;
        SetCurrentTime(t_next);

        std::cout << "Starting step " << n+1 << "\n";

        CalculatePredictions(u_pred, v_pred);

        this->fAnalysis->AssembleResidual();
        this->fLoadVector = fAnalysis->Rhs();

        CalculateEquilibrium(u_next, u_pred, v_pred);

        CorrectPredictions(a_next, v_next, u_next, u_pred, v_pred);

        if(energyOn){
            for(int64_t i = 0; i < u_next.Rows(); i++){
                externalWork += 0.5 * (u_next(i, 0) - fDisplacement(i, 0)) * (loadPrev(i, 0) + fLoadVector(i, 0));
            }
        }
        if(fElementBalanceOn){
            WriteElementBalance(balanceFile, n + 1, t_next, fDisplacement, u_next, v_next, loadPrev, fLoadVector);
        }
        if(energyOn || fElementBalanceOn) loadPrev = fLoadVector;

        this->fDisplacement = u_next;
        this->fVelocity = v_next;
        this->fAcceleration = a_next;

        SaveResults();
        PostProcessTimeStep(fInputFile["Dimension"], n+1);
        if(energyOn) writeEnergy(n + 1, t_next);
        if(probesOn) WriteProbes(probeFile, n + 1, t_next);
        if(nodesOn) WriteNodes(nodeFile, n + 1, t_next);
    }
    if(fElementBalanceOn) ReportElementBalance();
}

void DynamicSimulation::CalculatePredictions(TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred){

    TPZFMatrix<STATE> resv;
    TPZFMatrix<STATE> resa;

    REAL mult = fDt;
    fVelocity.MultiplyByScalar(mult, resv);
    mult = fDt * fDt * (0.5 - fBeta);
    fAcceleration.MultiplyByScalar(mult, resa);

    u_pred = fDisplacement + resv + resa;

    mult = fDt * (1. - fGamma);
    resa.Zero();
    fAcceleration.MultiplyByScalar(mult, resa);
    v_pred = fVelocity + resa;
}

void DynamicSimulation::CalculateEquilibrium(TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred) {

    TPZFMatrix<STATE> Mu = u_pred;
    Mu.Zero();
    TPZFMatrix<STATE> Cv(u_pred.Rows(), 1, 0.);
    TPZFMatrix<STATE> resU;

    REAL mult = 1. / (fBeta * fDt * fDt);
    u_pred.MultiplyByScalar(mult, resU);
    fMassMatrix->Multiply(resU, Mu);

    TPZFMatrix<STATE> resV = u_pred * (fGamma / (fBeta * fDt)) - v_pred;
    fDampMatrix->Multiply(resV, Cv);

    fAnalysis->Rhs() = fLoadVector + Mu + Cv;
    fAnalysis->MatrixSolver<STATE>().SetMatrix(fEffectiveSys);

    fAnalysis->Solve();
    if(IsFullHybrid() && !fEffectiveFactorizationChecked){
        CheckSaddlePointFactorization(*fEffectiveSys, "effective matrix");
        fEffectiveFactorizationChecked = true;
    }
    fAnalysis->LoadSolution();
    u_next = fAnalysis->Solution();
}

void DynamicSimulation::CorrectPredictions(TPZFMatrix<STATE> &a_next, TPZFMatrix<STATE> &v_next, TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred){

    TPZFMatrix<STATE> resA;
    TPZFMatrix<STATE> resU;

    REAL mult = 1. / (fBeta * fDt * fDt);
    resU = u_next - u_pred;
    resU.MultiplyByScalar(mult, a_next);

    mult = fGamma * fDt;
    resA.Zero();
    a_next.MultiplyByScalar(mult, resA);
    v_next = v_pred + resA;
}


// ========== 7. RK4 on the condensed velocity-stress system ==========

void DynamicSimulation::GlobalEquationSpaces(TPZVec<int> &space) const{

    if(!fCondensed || !fCmesh) DebugStop();
    TPZManVector<int, 100> fullSpace, condensed;
    EquationSpaceMap(fullSpace, condensed);
    const int64_t neqGlobal = fCmesh->NEquations();
    if(neqGlobal > fullSpace.size()) DebugStop();

    constexpr int lambdaSpace = 0, rSpace = 3;
    space.Resize(neqGlobal);
    for(int64_t i = 0; i < fullSpace.size(); i++){
        const bool global = (i < neqGlobal);
        if(global == (condensed[i] != 0)){
            PZError << "GlobalEquationSpaces: equation " << i << (global ? " is condensed" : " is not condensed")
                    << ", but the global equations must be the first " << neqGlobal << " of the full vector\n";
            DebugStop();
        }
        if(!global) continue;
        if(fullSpace[i] != lambdaSpace && fullSpace[i] != rSpace){
            PZError << "GlobalEquationSpaces: global equation " << i << " belongs to space " << fullSpace[i]
                    << " (expected 0 = lambda or 3 = r)\n";
            DebugStop();
        }
        space[i] = fullSpace[i];
    }
}

void DynamicSimulation::MeanBlocks(std::vector<MeanBlock> &blocks) const{

    if(!fCondensed) DebugStop();
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;
    int64_t nR = 0;
    for(int64_t i = 0; i < space.size(); i++) if(space[i] == rSpace) nR++;

    auto *mp = dynamic_cast<TPZMultiphysicsCompMesh *>(fCmesh);
    if(!mp) DebugStop();
    const TPZVec<TPZCompMesh *> &meshvec = mp->MeshVector();
    const TPZVec<int> &active = mp->GetActiveApproximationSpaces();
    if(meshvec.size() != 4 || !active[rSpace]) DebugStop();
    int64_t firstR = 0;
    for(int isp = 0; isp < rSpace; isp++) if(active[isp]) firstR += meshvec[isp]->NConnects();

    const int dim = fCmesh->Dimension();
    blocks.clear();
    for(TPZCompEl *cel : meshvec[rSpace]->ElementVec()){
        if(!cel) continue;
        TPZGeoEl *gel = cel->Reference();
        if(!gel || gel->Dimension() != dim || !fVolElsIds.count(gel->MaterialId())) continue;
        if(cel->NConnects() != 1) DebugStop();
        const TPZConnect &c = mp->ConnectVec()[firstR + cel->ConnectIndex(0)];
        const int64_t pos = fCmesh->Block().Position(c.SequenceNumber());
        if(fCmesh->Block().Size(c.SequenceNumber()) != 3) DebugStop();
        for(int i = 0; i < 3; i++) if(pos + i >= space.size() || space[pos + i] != rSpace) DebugStop();
        blocks.push_back({gel, pos});
    }
    if(3 * int64_t(blocks.size()) != nR) DebugStop();
}

void DynamicSimulation::AssembleCondensedMeanSystem(){

    if(!fCondensed || !fAnalysis) DebugStop();
    auto assemble = [this](TPZDynamicHybridElasticity2D::AssemblyMode mode){
        SetHybridAssemblyMode(mode);
        fAnalysis->MatrixSolver<STATE>().ResetMatrix();
        fAnalysis->Assemble();
        return fAnalysis->MatrixSolver<STATE>().Matrix()->Clone();
    };
    TPZAutoPointer<TPZMatrix<STATE>> stiff = assemble(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
    fCondensedMeanSystem = assemble(TPZDynamicHybridElasticity2D::AssemblyMode::EStiffMeanMass);
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
    if(fCondensedMeanSystem->Rows() != fCmesh->NEquations() || stiff->Rows() != fCmesh->NEquations()) DebugStop();

    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;
    ForEachStoredEntry(*fCondensedMeanSystem.operator->(), [&](int64_t i, int64_t j, STATE &v){
        if(space[i] == rSpace && space[j] == rSpace) v -= stiff->GetVal(i, j);
    });
}

void DynamicSimulation::CheckMeanMass(){

    if(!fCondensedMeanSystem) DebugStop();
    const int dim = fCmesh->Dimension();
    if(dim != 2) DebugStop();
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;
    int64_t nR = 0;
    for(int64_t i = 0; i < space.size(); i++) if(space[i] == rSpace) nR++;
    TPZMatrix<STATE> &K = *fCondensedMeanSystem.operator->();

    std::vector<MeanBlock> blocks;
    MeanBlocks(blocks);

    constexpr REAL tolGeom = 1.e-9;
    int64_t nBlocks = 0, nRect = 0;
    STATE totalMass = 0., geomMass = 0., maxAsym = 0., maxTrans = 0., maxMoment = 0., maxJErr = 0.;
    for(const MeanBlock &blk : blocks){
        TPZGeoEl *gel = blk.gel;
        const int64_t pos = blk.pos;
        auto *mat = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(gel->MaterialId()));
        if(!mat) DebugStop();
        const STATE rho = mat->MassDensity();

        TPZFNMatrix<9, STATE> Me(3, 3);
        for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++) Me(i, j) = K.GetVal(pos + i, pos + j);
        nBlocks++;

        const STATE m = Me(0, 0);
        const STATE area = gel->Volume();
        const STATE h = std::sqrt(area);
        totalMass += m;
        geomMass += rho * area;
        for(int i = 0; i < 3; i++) for(int j = 0; j < 3; j++){
            maxAsym = std::max(maxAsym, std::abs(Me(i, j) - Me(j, i)) / m);
        }
        maxTrans = std::max({maxTrans, std::abs(Me(1, 1) - m) / m, std::abs(Me(0, 1)) / m});
        maxMoment = std::max({maxMoment, std::abs(Me(0, 2)) / (m * h), std::abs(Me(1, 2)) / (m * h)});

        if(gel->Type() == EQuadrilateral){
            TPZManVector<REAL, 3> x0(3), x1(3), x2(3), x3(3);
            gel->NodePtr(0)->GetCoordinates(x0);
            gel->NodePtr(1)->GetCoordinates(x1);
            gel->NodePtr(2)->GetCoordinates(x2);
            gel->NodePtr(3)->GetCoordinates(x3);
            REAL a2 = 0., b2 = 0., dot = 0., gap = 0.;
            for(int d = 0; d < 3; d++){
                a2 += (x1[d] - x0[d]) * (x1[d] - x0[d]);
                b2 += (x3[d] - x0[d]) * (x3[d] - x0[d]);
                dot += (x1[d] - x0[d]) * (x3[d] - x0[d]);
                gap += std::abs(x2[d] - x1[d] - x3[d] + x0[d]);
            }
            const REAL a = std::sqrt(a2), b = std::sqrt(b2);
            if(std::abs(dot) <= tolGeom * a * b && gap <= tolGeom * (a + b)){
                const STATE J = rho * a * b * (a2 + b2) / 12.;
                maxJErr = std::max(maxJErr, std::abs(Me(2, 2) - J) / J);
                nRect++;
            }
        }
    }
    if(3 * nBlocks != nR) DebugStop();

    constexpr STATE tol = 1.e-12, tolJ = 1.e-9;
    auto verdict = [](STATE v, STATE t){ return v <= t ? "OK" : "WARNING"; };
    const STATE massErr = std::abs(totalMass - geomMass) / geomMass;
    std::cout << "\n------- Mean mass M: r-r block of [A B^T; B M] (EStiffMeanMass) -------\n";
    std::cout << "Element blocks             : " << nBlocks << " (r equations " << 3 * nBlocks << " of " << nR << ")\n";
    std::cout << "Total mass sum m_e         : " << totalMass << ", rho |Omega| from the geometry " << geomMass
              << ", rel. diff " << massErr << "  " << verdict(massErr, tol) << "\n";
    std::cout << "Symmetry of M_e            : " << maxAsym << "  " << verdict(maxAsym, tol) << "\n";
    std::cout << "Translations: m I          : " << maxTrans << "  " << verdict(maxTrans, tol) << "\n";
    std::cout << "First moments |S| / (m h)  : " << maxMoment << "  (zero when x_c is the area centroid)\n";
    if(nRect > 0){
        std::cout << "Rotary inertia, rectangles : " << nRect << " elements, max rel. error vs rho a b (a^2+b^2)/12 "
                  << maxJErr << "  " << verdict(maxJErr, tolJ) << "\n";
    }

    std::cout << "-----------------------------------------------------------------------\n\n";
}

void DynamicSimulation::BuildRK4Matrices(){

    if(!fCondensedMeanSystem) DebugStop();
    if(fCondensedMeanSystem->IsDecomposed() != ENoDecompose) DebugStop();
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    const int64_t neq = space.size();
    if(fCondensedMeanSystem->Rows() != neq) DebugStop();
    constexpr int rSpace = 3;
    int64_t nR = 0;
    for(int64_t i = 0; i < neq; i++) if(space[i] == rSpace) nR++;

    fMassMatrix = fCondensedMeanSystem->Clone();
    ForEachStoredEntry(*fMassMatrix.operator->(), [&](int64_t i, int64_t j, STATE &v){
        if((space[i] == rSpace) != (space[j] == rSpace)) v = 0.;
    });
    fStiffMatrix = fCondensedMeanSystem->Clone();
    ForEachStoredEntry(*fStiffMatrix.operator->(), [&](int64_t i, int64_t j, STATE &v){
        if((space[i] == rSpace) == (space[j] == rSpace)) v = 0.;
    });

    std::mt19937 gen(20261211);
    std::uniform_real_distribution<REAL> dist(-1., 1.);
    TPZFMatrix<STATE> x(neq, 1), full, split, coupled;
    for(int64_t i = 0; i < neq; i++) x(i, 0) = dist(gen);
    fCondensedMeanSystem->Multiply(x, full);
    fMassMatrix->Multiply(x, split);
    fStiffMatrix->Multiply(x, coupled);
    split += coupled;
    const STATE splitErr = Norm(full - split) / Norm(full);

    fCondensedMeanSystem = TPZAutoPointer<TPZMatrix<STATE>>();

    fMassFactored = fMassMatrix->Clone();
    ConfigureSaddlePointSolver(*fMassFactored);
    fMassFactored->Decompose(ELDLt);

    TPZFMatrix<STATE> y(neq, 1), res;
    for(int64_t i = 0; i < neq; i++) y(i, 0) = dist(gen);
    TPZFMatrix<STATE> z = y;
    fMassFactored->SolveDirect(z, ELDLt);
    fMassMatrix->Multiply(z, res);
    const STATE solveErr = Norm(res - y) / Norm(y);

    constexpr STATE tol = 1.e-12;
    std::cout << "\n------- RK4 matrices: mass blockdiag(A, M), coupling [0 B^T; B 0] -------\n";
    std::cout << "Global equations           : " << neq << " (lambda " << neq - nR << ", r " << nR << ")\n";
    std::cout << "(mass + coupling) x vs [A B^T; B M] x : " << splitErr << "  " << (splitErr <= tol ? "OK" : "WARNING") << "\n";
    CheckCondensedMassFactorization(*fMassFactored);
    std::cout << "Solve |mass z - y| / |y|   : " << solveErr << "  " << (solveErr <= tol ? "OK" : "WARNING") << "\n";
    std::cout << "[A B^T; B M] released\n";
    std::cout << "-------------------------------------------------------------------------\n\n";
}

bool DynamicSimulation::CheckCondensedMassFactorization(const TPZMatrix<STATE> &mat) const{
#ifdef PZ_USING_MKL
    auto *pardisoMat = dynamic_cast<const TPZSYsmpMatrixPardiso<STATE> *>(&mat);
    if(!pardisoMat){
        std::cout << "Mass factorization         : not a Pardiso matrix, inertia not checked\n";
        return true;
    }
    if(pardisoMat->IsDecomposed() == ENoDecompose) DebugStop();
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;
    int64_t nR = 0;
    for(int64_t i = 0; i < space.size(); i++) if(space[i] == rSpace) nR++;
    const int64_t nLambda = space.size() - nR;
    const TPZVec<long long> param = const_cast<TPZSYsmpMatrixPardiso<STATE> *>(pardisoMat)->GetPardisoControl().GetParam();
    const bool ok = (param[21] == nR && param[22] == nLambda && param[13] == 0);
    std::cout << "Mass factorization (LDLt)  : inertia +" << param[21] << " -" << param[22] << " (expected +" << nR
              << " -" << nLambda << "), perturbed pivots " << param[13] << "  " << (ok ? "OK" : "WARNING") << "\n";
    return ok;
#else
    std::cout << "Mass factorization         : inertia check needs Pardiso (PZ_USING_MKL), skipped\n";
    return true;
#endif
}

TPZFMatrix<STATE> DynamicSimulation::ProjectMean(const InitialFunction &w){

    if(!fMassFactored || fMassFactored->IsDecomposed() != ELDLt) DebugStop();
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    const int64_t neq = space.size();
    constexpr int rSpace = 3;
    TPZFMatrix<STATE> z(neq, 1, 0.);
    if(!w) return z;

    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        if(!matVol) DebugStop();
        matVol->SetProjectionFunction(w, TPZDynamicHybridElasticity2D::ProjectionTarget::EDisplacement);
    }
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EMeanProjection);
    fAnalysis->AssembleResidual();
    z = fAnalysis->Rhs();
    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        matVol->SetProjectionFunction(nullptr, TPZDynamicHybridElasticity2D::ProjectionTarget::EDisplacement);
    }
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
    if(z.Rows() != neq) DebugStop();
    for(int64_t i = 0; i < neq; i++) if(space[i] != rSpace) z(i, 0) = 0.;

    fMassFactored->SolveDirect(z, ELDLt);
    for(int64_t i = 0; i < neq; i++) if(space[i] != rSpace) z(i, 0) = 0.;
    return z;
}

void DynamicSimulation::CalculateInitialCondition(){

    if(!fCondensed || !fMassFactored || !fMassMatrix || !fStiffMatrix) DebugStop();
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    const int64_t neq = space.size();
    constexpr int rSpace = 3;

    fMeanDisplacement = ProjectMean(fInitialDisplacementFunction);
    const TPZFMatrix<STATE> vMean0 = ProjectMean(fInitialVelocityFunction);

    SetCurrentTime(0.);
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
    fAnalysis->AssembleResidual();
    TPZFMatrix<STATE> rhs = fAnalysis->Rhs();
    if(rhs.Rows() != neq) DebugStop();

    TPZFMatrix<STATE> BTu;
    fStiffMatrix->Multiply(fMeanDisplacement, BTu);
    TPZFMatrix<STATE> Flambda(neq, 1, 0.);
    for(int64_t i = 0; i < neq; i++){
        if(space[i] == rSpace){
            rhs(i, 0) = 0.;
            continue;
        }
        Flambda(i, 0) = rhs(i, 0);
        rhs(i, 0) -= BTu(i, 0);
    }
    fLoadLambda0 = Flambda;
    fStageLoadValid = false;
    TPZFMatrix<STATE> lambda0 = rhs;
    fMassFactored->SolveDirect(lambda0, ELDLt);
    for(int64_t i = 0; i < neq; i++) if(space[i] == rSpace) lambda0(i, 0) = 0.;

    TPZFMatrix<STATE> y0 = lambda0;
    y0 += vMean0;
    fAnalysis->Solution() = y0;

    TPZFMatrix<STATE> Alambda;
    fMassMatrix->Multiply(lambda0, Alambda);
    STATE res2 = 0., nA = 0., nB = 0., nF = 0.;
    for(int64_t i = 0; i < neq; i++){
        if(space[i] == rSpace) continue;
        const STATE r = Alambda(i, 0) + BTu(i, 0) - Flambda(i, 0);
        res2 += r * r;
        nA += Alambda(i, 0) * Alambda(i, 0);
        nB += BTu(i, 0) * BTu(i, 0);
        nF += Flambda(i, 0) * Flambda(i, 0);
    }
    const STATE scale = std::sqrt(std::max({nA, nB, nF}));
    const STATE relRes = (scale > 0.) ? std::sqrt(res2) / scale : std::sqrt(res2);

    std::cout << "\n------------- Initial condition y_0 = [lambda_0 ; vmean_0] -------------\n";
    std::cout << "|umean_0|, |vmean_0|        : " << Norm(fMeanDisplacement) << ", " << Norm(vMean0)
              << (fInitialDisplacementFunction ? "" : "  (no u0 function: zero)")
              << (fInitialVelocityFunction ? "" : "  (no v0 function: zero)") << "\n";
    std::cout << "|F_lambda(0)|, |B^T umean_0|: " << std::sqrt(nF) << ", " << std::sqrt(nB) << "\n";
    std::cout << "|lambda_0|                  : " << Norm(lambda0) << "\n";
    std::cout << "|A lambda_0 + B^T umean_0 - F_lambda(0)| / max term : " << relRes << "  "
              << (relRes <= 1.e-12 ? "OK" : "WARNING") << "\n";
    std::cout << "------------------------------------------------------------------------\n\n";
}

void DynamicSimulation::CheckMeanProjection(const MeanExact &exactU0, const MeanExact &exactV0){

    std::vector<MeanBlock> blocks;
    MeanBlocks(blocks);
    constexpr STATE tol = 1.e-12, tolGeom = 1.e-9;
    auto verdict = [](STATE v, STATE t){ return v <= t ? "OK" : "WARNING"; };

    auto center = [](TPZGeoEl *gel, TPZManVector<REAL, 3> &xc){
        TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.);
        gel->CenterPoint(gel->NSides() - 1, qsi);
        xc.Resize(3);
        gel->X(qsi, xc);
    };

    auto compare = [&](const TPZFMatrix<STATE> &z, const std::function<void(TPZGeoEl *, TPZVec<STATE> &)> &exact){
        STATE errT = 0., errR = 0., scale = 0.;
        TPZManVector<STATE, 3> rex(3, 0.);
        for(const MeanBlock &blk : blocks){
            exact(blk.gel, rex);
            const STATE h = std::sqrt(blk.gel->Volume());
            for(int i = 0; i < 2; i++){
                errT = std::max(errT, std::abs(z(blk.pos + i, 0) - rex[i]));
                scale = std::max(scale, std::abs(rex[i]));
            }
            errR = std::max(errR, std::abs(z(blk.pos + 2, 0) - rex[2]) * h);
        }
        if(scale <= 0.) scale = 1.;
        return std::make_pair(errT / scale, errR / scale);
    };
    auto report = [&](const std::string &what, std::pair<STATE, STATE> e, STATE tolRot){
        std::cout << std::left << std::setw(28) << what << std::right << ": translation " << e.first << " "
                  << verdict(e.first, tol) << ", rotation x h " << e.second << " " << verdict(e.second, tolRot) << "\n";
    };

    std::cout << "\n------------- Mean projection (EMeanProjection) checks -------------\n";

    const TPZFMatrix<STATE> zT = ProjectMean([](const TPZVec<REAL> &x, TPZVec<STATE> &w){ w[0] = 1.; w[1] = 0.; });
    report("Translation (1, 0)", compare(zT, [](TPZGeoEl *, TPZVec<STATE> &r){ r[0] = 1.; r[1] = 0.; r[2] = 0.; }), tol);

    const REAL theta = 1.;
    const TPZFMatrix<STATE> zR = ProjectMean([theta](const TPZVec<REAL> &x, TPZVec<STATE> &w){ w[0] = -theta * x[1]; w[1] = theta * x[0]; });
    report("Rotation theta (-y, x)", compare(zR, [&](TPZGeoEl *gel, TPZVec<STATE> &r){
        TPZManVector<REAL, 3> xc;
        center(gel, xc);
        r[0] = -theta * xc[1];
        r[1] = theta * xc[0];
        r[2] = theta;
    }), tol);
    std::cout << "  (the rotation test also checks that x_c is NeoPZ's center)\n";

    if(exactU0) report("umean_0 vs exact means", compare(fMeanDisplacement, exactU0), tolGeom);
    if(exactV0) report("vmean_0 vs exact means", compare(fAnalysis->Solution(), exactV0), tolGeom);
    std::cout << "--------------------------------------------------------------------\n\n";
}

void DynamicSimulation::RungeKutta4th(){

    if(!fCmesh || !fAnalysis) DebugStop();
    bool condensedInput = SimulationFlag(fInputFile, "Condensed");
    if(!condensedInput){
        std::cout << "RK4 only works with 1st-Order condensed sytem.";
        DebugStop();
    }

    REAL dt = fDt;
    STATE t_next = fCurrentTime;
    if(fMeanDisplacement.Rows() != fAnalysis->Solution().Rows()) DebugStop();

    TPZFMatrix<STATE> y_n = fAnalysis->Solution();
    TPZFMatrix<STATE> k1, k2, k3, k4;

    for(int n = 0; n < fNSteps; n++){

        std::cout << "Starting step " << n+1 << "\n";

        ComputeStages(y_n, k1, k2, k3, k4);

        t_next = (n + 1)*dt;
        SetCurrentTime(t_next);

        AdvanceRK4(y_n, fMeanDisplacement, k1, k2, k3, k4);
        fAnalysis->Solution() = y_n;
    }
}

void DynamicSimulation::ComputeStages(const TPZFMatrix<STATE> &yn, TPZFMatrix<STATE> &k1, TPZFMatrix<STATE> &k2, TPZFMatrix<STATE> &k3, TPZFMatrix<STATE> &k4){

    REAL h = fDt;
    TPZFMatrix<STATE> y = yn;

    if(!fStiffMatrix || !fMassMatrix) DebugStop();

    if(!fMassFactored || fMassFactored->IsDecomposed() != ELDLt) DebugStop();

    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;
    if(fLoadLambda0.Rows() != int64_t(space.size())) DebugStop();

    const STATE tn = fCurrentTime;
    auto loadAt = [&](STATE t){
        SetCurrentTime(t);
        SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
        fAnalysis->AssembleResidual();
        TPZFMatrix<STATE> F = fAnalysis->Rhs();
        if(F.Rows() != fLoadLambda0.Rows()) DebugStop();
        STATE diff2 = 0., n0 = 0., nt = 0.;
        for(int64_t i = 0; i < F.Rows(); i++){
            if(space[i] == rSpace) continue;
            diff2 += (F(i, 0) - fLoadLambda0(i, 0)) * (F(i, 0) - fLoadLambda0(i, 0));
            n0 += fLoadLambda0(i, 0) * fLoadLambda0(i, 0);
            nt += F(i, 0) * F(i, 0);
            F(i, 0) = 0.;
        }
        if(std::sqrt(diff2) > 1.e-12 * std::sqrt(std::max(n0, nt))){
            PZError << "ComputeStages: F_lambda(t = " << t << ") differs from F_lambda(0) (relative "
                    << std::sqrt(diff2 / std::max(n0, nt)) << "). The RK4 path assumes a constant F_lambda "
                    << "(the lambda rows would need F_lambda'(t)).\n";
            DebugStop();
        }
        return F;
    };

    const bool reuseLoad = fStageLoadValid && std::abs(fStageLoadTime - tn) <= 1.e-10 * h;
    const TPZFMatrix<STATE> F_n = reuseLoad ? fStageLoad : loadAt(tn);
    const TPZFMatrix<STATE> F_half = loadAt(tn + h/2);
    const TPZFMatrix<STATE> F_next = loadAt(tn + h);
    SetCurrentTime(tn);
    fStageLoad = F_next;
    fStageLoadTime = tn + h;
    fStageLoadValid = true;

    auto slope = [this](const TPZFMatrix<STATE> &F, const TPZFMatrix<STATE> &y, TPZFMatrix<STATE> &k){
        fStiffMatrix->MultAdd(y, F, k, -1., 1.);
        fMassFactored->SolveDirect(k, ELDLt);
    };

    auto solVec = [&yn](TPZFMatrix<STATE> &y, const TPZFMatrix<STATE> &kn, double scale){
        y = yn;
        y.ZAXPY(scale, kn);
    };

    slope(F_n, y, k1);

    solVec(y, k1, h/2);
    slope(F_half, y, k2);

    solVec(y, k2, h/2);
    slope(F_half, y, k3);

    solVec(y, k3, h);
    slope(F_next, y, k4);
}

void DynamicSimulation::AdvanceRK4(TPZFMatrix<STATE> &y, TPZFMatrix<STATE> &umean, const TPZFMatrix<STATE> &k1,
                                   const TPZFMatrix<STATE> &k2, const TPZFMatrix<STATE> &k3, const TPZFMatrix<STATE> &k4){

    const REAL h = fDt;
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;
    if(y.Rows() != int64_t(space.size()) || umean.Rows() != y.Rows()) DebugStop();

    for(int64_t i = 0; i < y.Rows(); i++){
        if(space[i] != rSpace) continue;
        umean(i, 0) += h * y(i, 0) + h * h / 6. * (k1(i, 0) + k2(i, 0) + k3(i, 0));
    }

    y.ZAXPY(h / 6., k1);
    y.ZAXPY(h / 3., k2);
    y.ZAXPY(h / 3., k3);
    y.ZAXPY(h / 6., k4);
}

void DynamicSimulation::CheckRK4Step(){

    if(!fMassFactored || !fStiffMatrix || fDt <= 0.) DebugStop();
    if(fMeanDisplacement.Rows() != fAnalysis->Solution().Rows()) DebugStop();
    const REAL h = fDt;
    TPZManVector<int, 100> space;
    GlobalEquationSpaces(space);
    constexpr int rSpace = 3;

    const STATE t0 = fCurrentTime;
    const TPZFMatrix<STATE> savedLoad = fStageLoad;
    const STATE savedLoadTime = fStageLoadTime;
    const bool savedLoadValid = fStageLoadValid;

    const TPZFMatrix<STATE> y0 = fAnalysis->Solution();
    const TPZFMatrix<STATE> u0 = fMeanDisplacement;
    TPZFMatrix<STATE> y = y0, u = u0, k1, k2, k3, k4;
    fStageLoadValid = false;
    ComputeStages(y, k1, k2, k3, k4);
    AdvanceRK4(y, u, k1, k2, k3, k4);

    auto loadAt = [&](STATE t){
        SetCurrentTime(t);
        SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
        fAnalysis->AssembleResidual();
        TPZFMatrix<STATE> F = fAnalysis->Rhs();
        for(int64_t i = 0; i < F.Rows(); i++) if(space[i] != rSpace) F(i, 0) = 0.;
        return F;
    };
    const TPZFMatrix<STATE> load0 = loadAt(t0), loadHalf = loadAt(t0 + h / 2.), loadNext = loadAt(t0 + h);
    fCurrentTime = t0;
    fStageLoad = savedLoad;
    fStageLoadTime = savedLoadTime;
    fStageLoadValid = savedLoadValid;

    std::cout << "\n------------- RK4: one step against its Taylor polynomial -------------\n";
    const STATE loadScale = std::max({Norm(load0), Norm(loadHalf), Norm(loadNext)});
    if(Norm(loadHalf - load0) > 1.e-14 * loadScale || Norm(loadNext - load0) > 1.e-14 * loadScale){
        std::cout << "Load not constant over the step: check not applicable\n";
        std::cout << "-----------------------------------------------------------------------\n\n";
        return;
    }

    auto applyL = [this](const TPZFMatrix<STATE> &x){
        TPZFMatrix<STATE> r;
        fStiffMatrix->Multiply(x, r);
        r *= -1.;
        fMassFactored->SolveDirect(r, ELDLt);
        return r;
    };
    TPZFMatrix<STATE> f0;
    fStiffMatrix->MultAdd(y0, load0, f0, -1., 1.);
    fMassFactored->SolveDirect(f0, ELDLt);
    const TPZFMatrix<STATE> f1 = applyL(f0);
    const TPZFMatrix<STATE> f2 = applyL(f1);
    const TPZFMatrix<STATE> f3 = applyL(f2);

    TPZFMatrix<STATE> yPoly = y0;
    yPoly.ZAXPY(h, f0);
    yPoly.ZAXPY(h * h / 2., f1);
    yPoly.ZAXPY(h * h * h / 6., f2);
    yPoly.ZAXPY(h * h * h * h / 24., f3);

    TPZFMatrix<STATE> uPoly = u0;
    for(int64_t i = 0; i < uPoly.Rows(); i++){
        if(space[i] != rSpace) continue;
        uPoly(i, 0) += h * y0(i, 0) + h * h / 2. * f0(i, 0) + h * h * h / 6. * f1(i, 0) + h * h * h * h / 24. * f2(i, 0);
    }

    const STATE incY = Norm(yPoly - y0), incU = Norm(uPoly - u0);
    const STATE errY = Norm(y - yPoly) / incY, errU = Norm(u - uPoly) / incU;
    constexpr STATE tol = 1.e-12;
    std::cout << "h = " << h << ", |y0| = " << Norm(y0) << ", |y1 - y0| = " << incY << ", |umean1 - umean0| = " << incU << "\n";
    std::cout << "y:     |RK4 - polynomial| / |increment| : " << errY << "  " << (errY <= tol ? "OK" : "WARNING") << "\n";
    std::cout << "umean: |RK4 - polynomial| / |increment| : " << errU << "  " << (errU <= tol ? "OK" : "WARNING") << "\n";
    std::cout << "-----------------------------------------------------------------------\n\n";
}


// ========== 8. Hybrid utilities: assembly modes, full vectors, equation maps, Pardiso ==========

void DynamicSimulation::SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode mode){

    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        if(!matVol){
            PZError << "SetHybridAssemblyMode: volume material " << Id << " is not a TPZDynamicHybridElasticity2D\n";
            DebugStop();
        }
        matVol->SetAssemblyMode(mode);
    }
}

void DynamicSimulation::SetFullSolution(const TPZFMatrix<STATE> &U){

    TPZFMatrix<STATE> &sol = fCmesh->Solution();
    if(U.Rows() != sol.Rows() || U.Cols() != sol.Cols()) DebugStop();
    sol = U;
    fCmesh->TransferMultiphysicsSolution();
}

TPZFMatrix<STATE> DynamicSimulation::GetFullSolution() const{

    TPZFMatrix<STATE> &sol = fCmesh->Solution();
    return sol;
}

void DynamicSimulation::EquationSpaceMap(TPZVec<int> &space, TPZVec<int> &condensed) const{

    auto *mp = dynamic_cast<TPZMultiphysicsCompMesh *>(fCmesh);
    if(!mp) DebugStop();

    const int64_t neqFull = fCmesh->Solution().Rows();
    space.Resize(neqFull);
    space.Fill(-1);
    condensed.Resize(neqFull);
    condensed.Fill(0);

    const TPZVec<TPZCompMesh *> &meshvec = mp->MeshVector();
    const TPZVec<int> &active = mp->GetActiveApproximationSpaces();
    int64_t firstConnect = 0;
    for(int isp = 0; isp < meshvec.size(); isp++){
        if(!active[isp]) continue;
        const int64_t ncon = meshvec[isp]->NConnects();
        for(int64_t ic = firstConnect; ic < firstConnect + ncon; ic++){
            TPZConnect &c = mp->ConnectVec()[ic];
            const int64_t seq = c.SequenceNumber();
            if(seq < 0) continue;
            const int64_t pos = mp->Block().Position(seq);
            const int64_t size = mp->Block().Size(seq);
            for(int64_t ieq = pos; ieq < pos + size; ieq++){
                if(space[ieq] != -1) DebugStop();
                space[ieq] = isp;
                condensed[ieq] = c.IsCondensed() ? 1 : 0;
            }
        }
        firstConnect += ncon;
    }
    if(firstConnect != mp->NConnects()) DebugStop();
}

void DynamicSimulation::ZeroMultiplierSlots(TPZFMatrix<STATE> &U) const{

    if(!IsFullHybrid()) DebugStop();
    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    if(U.Rows() != space.size()) DebugStop();
    constexpr int lambdaSpace = 0;
    for(int64_t i = 0; i < U.Rows(); i++){
        if(space[i] == lambdaSpace) U(i, 0) = 0.;
    }
}

bool DynamicSimulation::IsFullHybrid() const{
    return fInputFile["Simulation"]["ApproximationType"] == 1 && !fCondensed;
}

void DynamicSimulation::ConfigureSaddlePointSolver(TPZMatrix<STATE> &mat) const{
#ifdef PZ_USING_MKL
    auto *pardisoMat = dynamic_cast<TPZSYsmpMatrixPardiso<STATE> *>(&mat);
    if(!pardisoMat) return;
    if(pardisoMat->IsDecomposed()){
        PZError << "ConfigureSaddlePointSolver: the matrix is already factored; call ResetMatrix() before assembling it\n";
        DebugStop();
    }
    TPZVec<long long> param(64, 0);
    param[0] = 1;
    param[1] = 0;
    param[3] = 0;
    param[4] = 0;
    param[9] = 8;
    param[10] = 1;
    param[12] = 1;
    param[20] = 1;
    param[26] = 1;
    param[27] = 0;
    param[34] = 1;
    auto &control = pardisoMat->GetPardisoControl();
    control.SetMatrixType(SymProp::Sym, TPZPardisoSolver<STATE>::MProperty::EIndefinite);
    control.SetParam(param);
#endif
}

void DynamicSimulation::CheckSaddlePointFactorization(const TPZMatrix<STATE> &mat, const std::string &where) const{
#ifdef PZ_USING_MKL
    auto *pardisoMat = dynamic_cast<const TPZSYsmpMatrixPardiso<STATE> *>(&mat);
    if(!pardisoMat) return;
    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    constexpr int lambdaSpace = 0;
    int64_t nLambda = 0;
    for(int64_t i = 0; i < space.size(); i++) if(space[i] == lambdaSpace) nLambda++;
    const int64_t nPositive = space.size() - nLambda;
    const TPZVec<long long> param = const_cast<TPZSYsmpMatrixPardiso<STATE> *>(pardisoMat)->GetPardisoControl().GetParam();
    const bool ok = (param[21] == nPositive && param[22] == nLambda);
    std::cout << (ok ? "" : "WARNING: ") << "Pardiso factorization (" << where << "): inertia +" << param[21] << " -" << param[22]
              << " (expected +" << nPositive << " -" << nLambda << "), perturbed pivots " << param[13] << "\n";
#endif
}


// ========== 9. Output ==========

void DynamicSimulation::GenerateOutFile(){
    this->fSolutionFile = new std::ofstream("Displacement-Solution.txt");
    this->fVelocityFile = new std::ofstream("Velocity-Solution.txt");
    this->fAccelerationFile = new std::ofstream("Acceleration-Solution.txt");
}

void DynamicSimulation::SaveResults(){

    auto &disp_sol = fDisplacement;

    std::string currentTime = "Simulation Time : " + std::to_string(fCurrentTime);
    disp_sol.Print(currentTime.c_str(), *fSolutionFile);
    fSolutionFile->flush();
    fVelocity.Print(currentTime.c_str(), *fVelocityFile);
    fVelocityFile->flush();
    fAcceleration.Print(currentTime.c_str(), *fAccelerationFile);
    fAccelerationFile->flush();

}

void DynamicSimulation::PostProcessTimeStep(int dimToPost, int step) {

    if(fCondensed){
        SetFullSolution(fDisplacement);
    }
    else{
        fAnalysis->LoadSolution(fDisplacement);
        fCmesh->TransferMultiphysicsSolution();
    }

    const std::string plotfile = fInputFile["MeshName"];
    const int vtkRes = fInputFile["Resolution"];
    TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
    if(fInputFile["Dimension"] == 1){
        fields.clear();
        fields = {"Displacement", "Strain", "Stress"};
    }
    if(ComputeErrorFields()){
        fields.push_back("ErrorEnergy");
        fields.push_back("ErrorL2");
    }
    auto vtk = TPZVTKGenerator(fCmesh, fields, plotfile, vtkRes, dimToPost);
    vtk.SetStep(step);
    int nthreads = 0;
    vtk.SetNThreads(nthreads);
    vtk.Do();

    const std::string vtkFilename = plotfile + "." + std::to_string(step) + ".vtk";

    fVtkSeries["files"].push_back({
                                {"name", vtkFilename},
                                {"time", fCurrentTime}
                                });

    std::ofstream seriesFile(plotfile + ".vtk.series");
    seriesFile << fVtkSeries.dump(2);
}


// ========== 10. Energy, errors and probes ==========

DynamicSimulation::EnergyValues DynamicSimulation::ComputeEnergy(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V){

    EnergyValues energy;
    IntegrateVolumeFields(U, V, 0, [&energy](const PointFields &pt){
        STATE vv = 0., epsDeps = 0.;
        for(int s = 0; s < pt.nstate; s++) vv += pt.vh[s] * pt.vh[s];
        for(int a = 0; a < pt.nstrain; a++){
            for(int b = 0; b < pt.nstrain; b++) epsDeps += pt.epsh[a] * pt.D.GetVal(a, b) * pt.epsh[b];
        }
        energy.kinetic += 0.5 * pt.weight * pt.rho * vv;
        energy.strain += 0.5 * pt.weight * epsDeps;
    });
    return energy;
}

DynamicSimulation::EnergyErrors DynamicSimulation::ComputeEnergyError(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V,
                                                                      REAL time, int extraOrder){

    if(!fExactSolution){
        PZError << "ComputeEnergyError: no exact solution (call SetExactSolution)\n";
        DebugStop();
    }
    EnergyErrors err;
    TPZManVector<STATE, 3> u(3, 0.), v(3, 0.);
    TPZFNMatrix<9, STATE> gradU(3, 3, 0.);
    IntegrateVolumeFields(U, V, extraOrder, [&](const PointFields &pt){
        u.Fill(0.); v.Fill(0.); gradU.Zero();
        fExactSolution(pt.x, time, u, v, gradU);

        TPZManVector<STATE, 3> eps(pt.nstrain, 0.);
        if(pt.nstrain == 1) eps[0] = gradU(0, 0);
        else{
            eps[0] = gradU(0, 0);
            eps[1] = gradU(1, 1);
            eps[2] = gradU(0, 1) + gradU(1, 0);
        }

        STATE ev2 = 0., vv = 0., eu2 = 0., eDe = 0., epsDeps = 0.;
        for(int s = 0; s < pt.nstate; s++){
            ev2 += (v[s] - pt.vh[s]) * (v[s] - pt.vh[s]);
            vv += v[s] * v[s];
            eu2 += (u[s] - pt.uh[s]) * (u[s] - pt.uh[s]);
        }
        for(int a = 0; a < pt.nstrain; a++){
            for(int b = 0; b < pt.nstrain; b++){
                eDe += (eps[a] - pt.epsh[a]) * pt.D.GetVal(a, b) * (eps[b] - pt.epsh[b]);
                epsDeps += eps[a] * pt.D.GetVal(a, b) * eps[b];
            }
        }
        err.energyNorm += 0.5 * pt.weight * (pt.rho * ev2 + eDe);
        err.exactEnergy += 0.5 * pt.weight * (pt.rho * vv + epsDeps);
        err.l2Displacement += pt.weight * eu2;
    });
    err.energyNorm = std::sqrt(err.energyNorm);
    err.l2Displacement = std::sqrt(err.l2Displacement);
    return err;
}

bool DynamicSimulation::ComputeErrorFields(){

    if(!fExactSolution || fInputFile["Dimension"] != 1) return false;
    if(!fCmesh) DebugStop();

    const int intOrder = int(fInputFile["Simulation"]["pOrder"]) + int(fInputFile["Simulation"]["internalOrder"]) + 4;
    auto exactNow = [this](const TPZVec<REAL> &x, TPZVec<STATE> &u, TPZFMatrix<STATE> &gradU){
        TPZManVector<STATE, 3> v(3, 0.);
        fExactSolution(x, fCurrentTime, u, v, gradU);
    };
    int nErrors = -1;
    for(int Id : fVolElsIds){
        auto *mat = dynamic_cast<TPZElasticity1D *>(fCmesh->FindMaterial(Id));
        if(!mat){
            PZError << "ComputeErrorFields: volume material " << Id << " is not a 1D elasticity material\n";
            DebugStop();
        }
        mat->SetExactSol(exactNow, intOrder);
        if(nErrors >= 0 && nErrors != mat->NEvalErrors()) DebugStop();
        nErrors = mat->NEvalErrors();
    }

    fCmesh->ElementSolution().Redim(fCmesh->NElements(), nErrors);
    TPZManVector<REAL, 3> total(nErrors, 0.);
    fCmesh->EvaluateError(true, total, fVolElsIds);
    return true;
}

void DynamicSimulation::IntegrateVolumeFields(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V, int extraOrder,
                                              const std::function<void(const PointFields &)> &integrand){

    if(!fCmesh) DebugStop();
    const int64_t neq = fCmesh->NEquations();
    if(U.Rows() != neq || V.Rows() != neq){
        PZError << "IntegrateVolumeFields: the vectors must be full (" << neq << " equations); got "
                << U.Rows() << " and " << V.Rows() << "\n";
        DebugStop();
    }
    if(extraOrder < 0) DebugStop();

    TPZCompMesh *mesh = DisplacementFieldMesh();
    const bool hybrid = (mesh != fCmesh);
    const TPZFMatrix<STATE> Umesh = ToDisplacementMesh(U);
    const TPZFMatrix<STATE> Vmesh = ToDisplacementMesh(V);

    PointFields pt;
    for(TPZCompEl *cel : mesh->ElementVec()){
        if(!cel || !cel->Reference()) continue;
        const int matId = cel->Reference()->MaterialId();
        if(fVolElsIds.find(matId) == fVolElsIds.end()) continue;
        auto *intel = dynamic_cast<TPZInterpolationSpace *>(cel);
        if(!intel) DebugStop();
        if(intel->NConnects() == 0) continue;

        TPZMaterial *material = fCmesh->FindMaterial(matId);
        auto *mat1D = dynamic_cast<TPZDynamicElasticity1D *>(material);
        auto *mat2D = dynamic_cast<TPZDynamicElasticity2D *>(material);
        auto *matHyb = dynamic_cast<TPZDynamicHybridElasticity2D *>(material);
        if(hybrid ? !matHyb : (!mat1D && !mat2D)){
            PZError << "IntegrateVolumeFields: volume material " << matId << " is not a "
                    << (hybrid ? "TPZDynamicHybridElasticity2D" : "H1 dynamic material (1D or 2D)") << "\n";
            DebugStop();
        }
        pt.gelIndex = cel->Reference()->Index();
        pt.rho = mat1D ? mat1D->MassDensity() : (mat2D ? mat2D->MassDensity() : matHyb->MassDensity());
        pt.nstate = mat1D ? 1 : 2;
        if(material->NStateVariables() != pt.nstate) DebugStop();
        pt.nstrain = mat1D ? 1 : 3;

        TPZManVector<int64_t, 60> eqs;
        ElementEquations(intel, eqs);
        const int64_t nloc = eqs.size();
        TPZFNMatrix<60, STATE> ue(nloc, 1, 0.), ve(nloc, 1, 0.);
        for(int64_t k = 0; k < nloc; k++){
            ue(k, 0) = Umesh.GetVal(eqs[k], 0);
            ve(k, 0) = Vmesh.GetVal(eqs[k], 0);
        }

        TPZMaterialDataT<STATE> data;
        intel->InitMaterialData(data);
        data.p = intel->MaxOrder();
        TPZAutoPointer<TPZIntPoints> intrule = intel->GetIntegrationRule().Clone();
        if(extraOrder > 0){
            TPZManVector<int, 3> order(cel->Dimension(), intrule->GetMaxOrder() + extraOrder);
            intrule->SetOrder(order);
        }

        TPZManVector<REAL, 3> qsi(cel->Dimension(), 0.);
        for(int ip = 0; ip < intrule->NPoints(); ip++){
            intrule->Point(ip, qsi, pt.weight);
            data.intLocPtIndex = ip;
            intel->ComputeRequiredData(data, qsi);
            pt.weight *= std::fabs(data.detjac);
            pt.x = data.x;
            const TPZFMatrix<REAL> &phi = data.phi;
            const int64_t nshape = phi.Rows();

            TPZFNMatrix<60, REAL> dphidx(3, nshape, 0.);
            TPZAxesTools<REAL>::Axes2XYZ(data.dphix, dphidx, data.axes);

            pt.uh.Resize(pt.nstate); pt.uh.Fill(0.);
            pt.vh.Resize(pt.nstate); pt.vh.Fill(0.);
            pt.epsh.Resize(pt.nstrain); pt.epsh.Fill(0.);
            for(int64_t i = 0; i < nshape; i++){
                for(int s = 0; s < pt.nstate; s++){
                    pt.uh[s] += phi(i, 0) * ue(pt.nstate*i + s, 0);
                    pt.vh[s] += phi(i, 0) * ve(pt.nstate*i + s, 0);
                }
                if(mat1D){
                    pt.epsh[0] += dphidx(0, i) * ue(i, 0);
                }
                else{
                    pt.epsh[0] += dphidx(0, i) * ue(2*i, 0);
                    pt.epsh[1] += dphidx(1, i) * ue(2*i + 1, 0);
                    pt.epsh[2] += dphidx(1, i) * ue(2*i, 0) + dphidx(0, i) * ue(2*i + 1, 0);
                }
            }
            pt.D.Redim(pt.nstrain, pt.nstrain);
            if(mat1D) mat1D->ComputeD(data.x, pt.D);
            else if(mat2D) mat2D->ComputeD(data.x, pt.D);
            else matHyb->ComputeD(data.x, pt.D);

            integrand(pt);
        }
    }
}

TPZCompMesh *DynamicSimulation::DisplacementFieldMesh() const{

    if(!fCmesh) DebugStop();
    const int approxType = fInputFile["Simulation"]["ApproximationType"];
    if(approxType == 0) return fCmesh;
    if(approxType != 1 || fCondensed){
        PZError << "DisplacementFieldMesh: only implemented for H1 and the full (not condensed) hybrid system\n";
        DebugStop();
    }
    auto *mp = dynamic_cast<TPZMultiphysicsCompMesh *>(fCmesh);
    if(!mp || mp->MeshVector().size() < 2) DebugStop();
    return mp->MeshVector()[1];
}

TPZFMatrix<STATE> DynamicSimulation::ToDisplacementMesh(const TPZFMatrix<STATE> &W){

    TPZCompMesh *mesh = DisplacementFieldMesh();
    if(mesh == fCmesh) return W;
    const TPZFMatrix<STATE> previous = fCmesh->Solution();
    SetFullSolution(W);
    TPZFMatrix<STATE> Wmesh = mesh->Solution();
    SetFullSolution(previous);
    if(Wmesh.Rows() != mesh->NEquations()) DebugStop();
    return Wmesh;
}

void DynamicSimulation::ElementEquations(TPZInterpolationSpace *intel, TPZVec<int64_t> &eqs) const{

    TPZElementMatrixT<STATE> ef(intel->Mesh(), TPZElementMatrix::EF);
    intel->InitializeElementMatrix(ef);
    if(ef.HasDependency()){
        PZError << "ElementEquations: element " << intel->Index() << " has constrained connects (hanging nodes): not supported\n";
        DebugStop();
    }
    ef.ComputeDestinationIndices();
    const int64_t nloc = ef.fMat.Rows();
    if(ef.fSourceIndex.size() != nloc) DebugStop();
    eqs.Resize(nloc);
    eqs.Fill(-1);
    for(int64_t k = 0; k < nloc; k++) eqs[ef.fSourceIndex[k]] = ef.fDestinationIndex[k];
}

bool DynamicSimulation::LocatePoint(const TPZVec<REAL> &x, Probe &probe) const{

    TPZCompMesh *mesh = DisplacementFieldMesh();
    probe.x.Resize(3);
    probe.x.Fill(0.);
    for(int64_t i = 0; i < x.size() && i < 3; i++) probe.x[i] = x[i];
    probe.elIndex = -1;

    for(TPZCompEl *cel : mesh->ElementVec()){
        if(!cel || !cel->Reference()) continue;
        TPZGeoEl *gel = cel->Reference();
        if(fVolElsIds.find(gel->MaterialId()) == fVolElsIds.end()) continue;
        TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.);
        gel->CenterPoint(gel->NSides() - 1, qsi);
        TPZManVector<REAL, 3> xp = probe.x;
        if(!gel->ComputeXInverse(xp, qsi, 1.e-10)) continue;
        if(!gel->IsInParametricDomain(qsi, 1.e-8)) continue;
        TPZManVector<REAL, 3> qsiIn(qsi.size());
        gel->ProjectInParametricDomain(qsi, qsiIn);
        probe.elIndex = cel->Index();
        probe.qsi = qsiIn;
        return true;
    }
    return false;
}

void DynamicSimulation::EvaluateAtProbe(const Probe &probe, const TPZFMatrix<STATE> &Wmesh, TPZVec<STATE> &w) const{

    TPZCompMesh *mesh = DisplacementFieldMesh();
    auto *intel = dynamic_cast<TPZInterpolationSpace *>(mesh->Element(probe.elIndex));
    if(!intel) DebugStop();
    const int nstate = fCmesh->FindMaterial(intel->Reference()->MaterialId())->NStateVariables();

    TPZManVector<int64_t, 60> eqs;
    ElementEquations(intel, eqs);
    TPZMaterialDataT<STATE> data;
    intel->InitMaterialData(data);
    TPZManVector<REAL, 3> qsi = probe.qsi;
    intel->ComputeRequiredData(data, qsi);
    const TPZFMatrix<REAL> &phi = data.phi;
    if(phi.Rows() * nstate != eqs.size()) DebugStop();

    w.Resize(nstate);
    w.Fill(0.);
    for(int64_t i = 0; i < phi.Rows(); i++){
        for(int s = 0; s < nstate; s++) w[s] += phi(i, 0) * Wmesh.GetVal(eqs[nstate*i + s], 0);
    }
}

bool DynamicSimulation::SetupProbes(){

    fProbes.clear();
    const json &sim = fInputFile["Simulation"];
    if(!sim.contains("Probes")) return false;
    const json &list = sim.at("Probes");
    if(!list.is_array() || list.empty()){
        PZError << "SetupProbes: \"Probes\" must be a non-empty list of points [x, y, z]\n";
        DebugStop();
    }

    for(const json &point : list){
        if(!point.is_array() || point.empty() || point.size() > 3){
            PZError << "SetupProbes: each probe is a list of 1 to 3 coordinates; got " << point.dump() << "\n";
            DebugStop();
        }
        TPZManVector<REAL, 3> x(3, 0.);
        for(size_t i = 0; i < point.size(); i++) x[i] = point[i].get<REAL>();
        Probe probe;
        if(!LocatePoint(x, probe)){
            PZError << "SetupProbes: probe " << point.dump() << " is not inside any volume element\n";
            DebugStop();
        }
        fProbes.push_back(probe);
    }
    return true;
}

void DynamicSimulation::WriteProbes(std::ostream &out, int step, STATE time){

    const TPZFMatrix<STATE> Umesh = ToDisplacementMesh(fDisplacement);
    const TPZFMatrix<STATE> Vmesh = ToDisplacementMesh(fVelocity);
    const TPZFMatrix<STATE> Amesh = ToDisplacementMesh(fAcceleration);

    out << std::setw(6) << step << ' ' << std::setw(22) << time;
    TPZManVector<STATE, 3> uh, vh, ah;
    for(const Probe &probe : fProbes){
        EvaluateAtProbe(probe, Umesh, uh);
        EvaluateAtProbe(probe, Vmesh, vh);
        EvaluateAtProbe(probe, Amesh, ah);
        const int nstate = uh.size();
        for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << uh[s];
        for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << vh[s];
        for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << ah[s];
        if(fExactSolution){
            TPZManVector<STATE, 3> u(3, 0.), v(3, 0.);
            TPZFNMatrix<9, STATE> gradU(3, 3, 0.);
            fExactSolution(probe.x, time, u, v, gradU);
            for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << u[s];
            for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << v[s];
        }
    }
    out << '\n';
}

bool DynamicSimulation::SetupNodes(){

    fNodes.clear();
    if(!SimulationFlag(fInputFile, "NodalOutput")) return false;
    if(!fGmesh) DebugStop();

    std::set<int64_t> nodeIds;
    for(TPZGeoEl *gel : fGmesh->ElementVec()){
        if(!gel || gel->HasSubElement()) continue;
        if(fVolElsIds.find(gel->MaterialId()) == fVolElsIds.end()) continue;
        for(int in = 0; in < gel->NCornerNodes(); in++) nodeIds.insert(gel->NodeIndex(in));
    }
    std::vector<TPZManVector<REAL, 3>> coords;
    for(int64_t id : nodeIds){
        TPZManVector<REAL, 3> x(3, 0.);
        fGmesh->NodeVec()[id].GetCoordinates(x);
        coords.push_back(x);
    }
    std::sort(coords.begin(), coords.end(), [](const TPZManVector<REAL, 3> &a, const TPZManVector<REAL, 3> &b){
        for(int i = 0; i < 3; i++) if(a[i] != b[i]) return a[i] < b[i];
        return false;
    });

    for(const TPZManVector<REAL, 3> &x : coords){
        Probe node;
        if(!LocatePoint(x, node)) DebugStop();
        fNodes.push_back(node);
    }
    return true;
}

void DynamicSimulation::WriteNodes(std::ostream &out, int step, STATE time){

    const TPZFMatrix<STATE> Umesh = ToDisplacementMesh(fDisplacement);

    out << std::setw(6) << step << ' ' << std::setw(22) << time;
    TPZManVector<STATE, 3> uh;
    int nstate = 0;
    for(const Probe &node : fNodes){
        EvaluateAtProbe(node, Umesh, uh);
        nstate = uh.size();
        for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << uh[s];
    }
    if(fExactSolution){
        TPZManVector<STATE, 3> u(3, 0.), v(3, 0.);
        TPZFNMatrix<9, STATE> gradU(3, 3, 0.);
        for(const Probe &node : fNodes){
            u.Fill(0.); v.Fill(0.); gradU.Zero();
            fExactSolution(node.x, time, u, v, gradU);
            for(int s = 0; s < nstate; s++) out << ' ' << std::setw(22) << u[s];
        }
    }
    out << '\n';
}

std::map<int64_t, STATE> DynamicSimulation::ElementEnergies(const TPZFMatrix<STATE> &U, const TPZFMatrix<STATE> &V){

    std::map<int64_t, STATE> energy;
    IntegrateVolumeFields(U, V, 0, [&energy](const PointFields &pt){
        STATE vv = 0., epsDeps = 0.;
        for(int s = 0; s < pt.nstate; s++) vv += pt.vh[s] * pt.vh[s];
        for(int a = 0; a < pt.nstrain; a++){
            for(int b = 0; b < pt.nstrain; b++) epsDeps += pt.epsh[a] * pt.D.GetVal(a, b) * pt.epsh[b];
        }
        energy[pt.gelIndex] += 0.5 * pt.weight * (pt.rho * vv + epsDeps);
    });
    return energy;
}

void DynamicSimulation::SetupElementBalance(){

    if(!IsFullHybrid()){
        PZError << "SetupElementBalance: the element energy balance needs the full (not condensed) hybrid system\n";
        DebugStop();
    }
    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    constexpr int lambdaSpace = 0, uSpace = 1;
    const int64_t neq = space.size();
    if(neq != fCmesh->NEquations()) DebugStop();
    for(int64_t ieq = 0; ieq < neq; ieq++) if(space[ieq] != lambdaSpace && space[ieq] != uSpace) DebugStop();

    fEquationOwner.assign(neq, -1);
    const int dim = fGmesh->Dimension();
    for(TPZCompEl *cel : fCmesh->ElementVec()){
        if(!cel || !cel->Reference()) continue;
        TPZGeoEl *gel = cel->Reference();
        if(gel->Dimension() != dim || fVolElsIds.find(gel->MaterialId()) == fVolElsIds.end()) continue;
        for(int ic = 0; ic < cel->NConnects(); ic++){
            const int64_t seq = cel->Connect(ic).SequenceNumber();
            if(seq < 0) continue;
            const int64_t pos = fCmesh->Block().Position(seq);
            const int64_t size = fCmesh->Block().Size(seq);
            for(int64_t ieq = pos; ieq < pos + size; ieq++){
                if(space[ieq] != uSpace) continue;
                if(fEquationOwner[ieq] != -1) DebugStop();
                fEquationOwner[ieq] = gel->Index();
            }
        }
    }
    std::set<int64_t> owners;
    for(int64_t ieq = 0; ieq < neq; ieq++){
        if(space[ieq] == uSpace && fEquationOwner[ieq] < 0) DebugStop();
        if(fEquationOwner[ieq] >= 0) owners.insert(fEquationOwner[ieq]);
    }

    fInterfaceBlocks.clear();
    for(TPZCompEl *cel : fCmesh->ElementVec()){
        auto *intf = dynamic_cast<TPZMultiphysicsInterfaceElement *>(cel);
        if(!intf) continue;
        TPZElementMatrixT<STATE> ek(fCmesh, TPZElementMatrix::EK), ef(fCmesh, TPZElementMatrix::EF);
        intf->CalcStiff(ek, ef);
        if(ek.HasDependency()){
            PZError << "SetupElementBalance: interface element " << cel->Index() << " has constrained connects: not supported\n";
            DebugStop();
        }
        ek.ComputeDestinationIndices();
        const int64_t nloc = ek.fMat.Rows();
        if(ek.fSourceIndex.size() != nloc) DebugStop();
        InterfaceBlock block;
        block.eqs.Resize(nloc);
        for(int64_t k = 0; k < nloc; k++) block.eqs[ek.fSourceIndex[k]] = ek.fDestinationIndex[k];
        block.ek = ek.fMat;
        for(int64_t k = 0; k < nloc; k++){
            const int64_t ieq = block.eqs[k];
            if(space[ieq] == uSpace){
                if(block.elementGel < 0) block.elementGel = fEquationOwner[ieq];
                else if(block.elementGel != fEquationOwner[ieq]) DebugStop();
            }
            else if(block.faceKey < 0 || ieq < block.faceKey) block.faceKey = ieq;
        }
        if(block.elementGel < 0 || block.faceKey < 0) DebugStop();
        TPZGeoEl *faceGel = intf->Reference();
        if(!faceGel || faceGel->Dimension() != dim - 1 || dim != 2 || faceGel->NCornerNodes() != 2) DebugStop();
        block.xa.Resize(3, 0.);
        block.xb.Resize(3, 0.);
        block.normal.Resize(3, 0.);
        faceGel->NodePtr(0)->GetCoordinates(block.xa);
        faceGel->NodePtr(1)->GetCoordinates(block.xb);
        TPZGeoEl *elGel = fGmesh->Element(block.elementGel);
        TPZManVector<REAL, 3> qsi(elGel->Dimension()), xc(3, 0.);
        elGel->CenterPoint(elGel->NSides() - 1, qsi);
        elGel->X(qsi, xc);
        const REAL tx = block.xb[0] - block.xa[0], ty = block.xb[1] - block.xa[1];
        const REAL len = std::sqrt(tx * tx + ty * ty);
        if(len <= 0.) DebugStop();
        block.normal[0] = ty / len;
        block.normal[1] = -tx / len;
        const REAL side = block.normal[0] * (0.5 * (block.xa[0] + block.xb[0]) - xc[0])
                        + block.normal[1] * (0.5 * (block.xa[1] + block.xb[1]) - xc[1]);
        if(side == 0.) DebugStop();
        if(side < 0.){
            block.normal[0] = -block.normal[0];
            block.normal[1] = -block.normal[1];
        }
        fInterfaceBlocks.push_back(block);
    }
    if(fInterfaceBlocks.empty()) DebugStop();

    std::map<int64_t, std::vector<int64_t>> faceBlocks;
    for(int64_t ib = 0; ib < (int64_t)fInterfaceBlocks.size(); ib++) faceBlocks[fInterfaceBlocks[ib].faceKey].push_back(ib);
    auto lambdaEqs = [&](const InterfaceBlock &block){
        std::set<int64_t> eqs;
        for(int64_t k = 0; k < block.eqs.size(); k++) if(space[block.eqs[k]] == lambdaSpace) eqs.insert(block.eqs[k]);
        return eqs;
    };
    int64_t nInterior = 0, nBoundary = 0;
    for(const auto &[key, blocks] : faceBlocks){
        if(blocks.size() == 1){ nBoundary++; continue; }
        if(blocks.size() != 2) DebugStop();
        InterfaceBlock &b0 = fInterfaceBlocks[blocks[0]], &b1 = fInterfaceBlocks[blocks[1]];
        if(b0.elementGel == b1.elementGel || lambdaEqs(b0) != lambdaEqs(b1)) DebugStop();
        b0.interiorFace = b1.interiorFace = true;
        nInterior++;
    }

    fElementEnergyPrev = ElementEnergies(fDisplacement, fVelocity);
    if(fElementEnergyPrev.size() != owners.size()) DebugStop();
    for(const auto &it : fElementEnergyPrev) if(!owners.count(it.first)) DebugStop();
    fElementBalanceStats = ElementBalanceStats();
    for(const auto &it : fElementEnergyPrev) fElementBalanceStats.energy0 += it.second;
    std::cout << "Element energy balance    : " << fElementEnergyPrev.size() << " elements, "
              << fInterfaceBlocks.size() << " interface elements, " << nInterior << " interior faces, "
              << nBoundary << " boundary faces\n";
}

void DynamicSimulation::WriteElementBalance(std::ostream &out, int step, STATE time, const TPZFMatrix<STATE> &Uprev,
                                            const TPZFMatrix<STATE> &Unext, const TPZFMatrix<STATE> &Vnext,
                                            const TPZFMatrix<STATE> &Fprev, const TPZFMatrix<STATE> &Fnext){

    const int64_t neq = fEquationOwner.size();
    if(Uprev.Rows() != neq || Unext.Rows() != neq || Vnext.Rows() != neq || Fprev.Rows() != neq || Fnext.Rows() != neq){
        DebugStop();
    }

    std::map<int64_t, STATE> loadWork, interfaceWork, faceWork;
    STATE maxFaceFlux = 0., maxFaceWorkError = 0., maxExactFaceWork = 0.;
    for(int64_t ieq = 0; ieq < neq; ieq++){
        const int64_t owner = fEquationOwner[ieq];
        if(owner < 0) continue;
        loadWork[owner] += (Unext.GetVal(ieq, 0) - Uprev.GetVal(ieq, 0)) * 0.5 * (Fprev.GetVal(ieq, 0) + Fnext.GetVal(ieq, 0));
    }
    for(const InterfaceBlock &block : fInterfaceBlocks){
        const int64_t nloc = block.eqs.size();
        STATE w = 0.;
        for(int64_t i = 0; i < nloc; i++){
            const int64_t ieq = block.eqs[i];
            if(fEquationOwner[ieq] < 0) continue;
            const STATE du = Unext.GetVal(ieq, 0) - Uprev.GetVal(ieq, 0);
            for(int64_t j = 0; j < nloc; j++){
                const int64_t jeq = block.eqs[j];
                if(fEquationOwner[jeq] >= 0) continue;
                w += du * block.ek.GetVal(i, j) * 0.5 * (Uprev.GetVal(jeq, 0) + Unext.GetVal(jeq, 0));
            }
        }
        interfaceWork[block.elementGel] -= w;
        faceWork[block.faceKey] -= w;
        maxFaceFlux = std::max(maxFaceFlux, std::abs(w));
        if(fExactFaceWork){
            const STATE exact = fExactFaceWork(block.xa, block.xb, block.normal, time - fDt, time);
            maxFaceWorkError = std::max(maxFaceWorkError, std::abs(-w - exact));
            maxExactFaceWork = std::max(maxExactFaceWork, std::abs(exact));
        }
    }
    STATE maxInteriorFaceSum = 0., maxBoundaryFaceWork = 0.;
    for(const InterfaceBlock &block : fInterfaceBlocks){
        STATE &target = block.interiorFace ? maxInteriorFaceSum : maxBoundaryFaceWork;
        target = std::max(target, std::abs(faceWork[block.faceKey]));
    }

    const std::map<int64_t, STATE> energyNext = ElementEnergies(Unext, Vnext);
    if(energyNext.size() != fElementEnergyPrev.size()) DebugStop();
    STATE sumEnergy = 0., sumLoad = 0., sumInterface = 0., maxResidual = 0., maxInterface = 0.;
    int64_t elMax = -1;
    for(const auto &[gel, energy] : energyNext){
        const STATE residual = (energy - fElementEnergyPrev.at(gel)) - loadWork[gel] - interfaceWork[gel];
        sumEnergy += energy;
        sumLoad += loadWork[gel];
        sumInterface += interfaceWork[gel];
        if(elMax < 0 || std::abs(residual) > maxResidual){
            maxResidual = std::abs(residual);
            elMax = gel;
        }
        maxInterface = std::max(maxInterface, std::abs(interfaceWork[gel]));
    }
    fElementEnergyPrev = energyNext;

    ElementBalanceStats &st = fElementBalanceStats;
    const STATE scale = st.energy0 > 0. ? st.energy0 : 1.;
    st.maxResidual = std::max(st.maxResidual, maxResidual / scale);
    st.maxInterfaceWork = std::max(st.maxInterfaceWork, maxInterface / scale);
    st.maxSumInterfaceWork = std::max(st.maxSumInterfaceWork, std::abs(sumInterface) / scale);
    st.maxInteriorFaceSum = std::max(st.maxInteriorFaceSum, maxInteriorFaceSum / scale);
    st.maxBoundaryFaceWork = std::max(st.maxBoundaryFaceWork, maxBoundaryFaceWork / scale);
    st.maxFaceFlux = std::max(st.maxFaceFlux, maxFaceFlux / scale);
    if(maxFaceWorkError > st.maxFaceWorkError){
        st.maxFaceWorkError = maxFaceWorkError;
        st.stepMaxFaceWorkError = step;
    }
    st.maxExactFaceWork = std::max(st.maxExactFaceWork, maxExactFaceWork);

    out << std::setw(6) << step << ' ' << std::setw(22) << time << ' ' << std::setw(22) << sumEnergy << ' '
        << std::setw(22) << sumLoad << ' ' << std::setw(22) << sumInterface << ' ' << std::setw(22) << maxResidual << ' '
        << std::setw(6) << elMax << ' ' << std::setw(22) << maxResidual / scale << ' ' << std::setw(22) << maxInterface << ' '
        << std::setw(22) << maxInteriorFaceSum << ' ' << std::setw(22) << maxBoundaryFaceWork << ' ' << std::setw(22) << maxFaceFlux;
    if(fExactFaceWork) out << ' ' << std::setw(22) << maxFaceWorkError << ' ' << std::setw(22) << maxExactFaceWork;
    out << '\n';
}

void DynamicSimulation::ReportElementBalance() const{

    const ElementBalanceStats &st = fElementBalanceStats;
    std::cout << "Element energy balance (relative to E0 = " << st.energy0 << ", max over elements and steps):\n"
              << "  |R_K| = |dE_K - W_f,K - W_Gamma,K| : " << st.maxResidual << "\n"
              << "  |W_Gamma,K| (interface work)       : " << st.maxInterfaceWork << "\n"
              << "  |sum_K W_Gamma,K|                  : " << st.maxSumInterfaceWork << "\n"
              << "  |W_K->F + W_K'->F| (interior faces) : " << st.maxInteriorFaceSum << "\n"
              << "  |W_F| (Dirichlet faces)            : " << st.maxBoundaryFaceWork << "\n"
              << "  |W_K->F| (single face flux)        : " << st.maxFaceFlux << "\n";
    if(fExactFaceWork && st.maxExactFaceWork > 0.){
        std::cout << "Face work against the exact work (max over interface elements and steps):\n"
                  << "  |W_K<-F - W_ex| / max|W_ex|        : " << st.maxFaceWorkError / st.maxExactFaceWork
                  << " (step " << st.stepMaxFaceWorkError << ", max|W_ex| = " << st.maxExactFaceWork << ")\n";
    }
}
