#include "DynamicProblem.h"
#include <limits>

#ifdef PZ_USING_MKL
#include "TPZSYSMPPardiso.h"
#endif
#include "TPZSYSMPMatrix.h"

// Optional boolean flag in "Simulation" (bool or int). Missing key -> false.
// Reads through a const reference: a missing key is not inserted and does not throw.
static bool SimulationFlag(const json &input, const char *key){
    if(!input.contains("Simulation")) return false;
    const json &sim = input.at("Simulation");
    if(!sim.contains(key)) return false;
    const json &val = sim.at(key);
    return val.is_boolean() ? val.get<bool>() : (val.get<int>() != 0);
}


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
        if(domain.find("Name") == domain.end()) DebugStop(); // check if the information exists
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

    // Creating Nodes
    TPZManVector<TPZManVector<REAL, 3>, 100> coords(nNodes);
    TPZManVector<REAL, 3> coord(3, 0.0);
    for(int n = 0; n < nNodes; n++){
        coord[0] = h*n;
        coords[n] = coord;

        //TPZGeoNode nod(n, coord, *gmesh);
        gmesh->NodeVec()[n].Initialize(n, coord, *gmesh);
    }

    // Creating Elements and BCs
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
    int Dim = fInputFile["Dimension"];
    int pOrder = fInputFile["Simulation"]["pOrder"];
    int internalOrder = fInputFile["Simulation"]["internalOrder"];
    bool condensedInput = SimulationFlag(fInputFile, "Condensed"); // optional, default false

    std::set<int> layerIds;
    std::map<int,REAL> Elas; // matId --> Elas
    std::map<int,REAL> nu; // matId --> nu
    std::map<int,REAL> rho; // matId --> rho

    std::map<int,TPZManVector<double, 3>> preStress; 
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs; // matId --> HasForcingFunc
    std::map<int,int> bcHyb; // matId --> ShouldHybridize
    std::map<int,int> bcTypes; // matId --> Type
    std::map<int,TPZManVector<double, 2>> bcNormal; // matId --> unit normal to the surface
    std::map<int,TPZFMatrix<REAL>> bcValues1; // matId --> Value1
    std::map<int,TPZManVector<STATE, 2>> bcValues2; // matId --> Value2
    TPZFMatrix<STATE> bcValueMat(2,2,1.0);
    TPZManVector<STATE, 2>  bcValueVec = {0.0, 0.0};
    TPZManVector<STATE, 2>  bcNormalVec = {0.0, 0.0};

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
        fStoreMatIds.insert(bcId);
        bcForcingFuncs[bc["matId"]] = bc["ForcingFunction"];
        bcHyb[bc["matId"]] = bc["HybridizeBC"];
        bcTypes[bc["matId"]] = bc["Type"];
        bcValueVec[0] = bc["Value2"][0];
        bcValueVec[1] = bc["Value2"][1];
        bcValues2[bc["matId"]] = bcValueVec;
        if(bc.find("normal") != bc.end()){
            bcNormalVec[0] = bc["normal"][0];
            bcNormalVec[1] = bc["normal"][1];
            bcNormal[bc["matId"]] = bcNormalVec;
        }
        if(bc.find("Value1") != bc.end()){
            bcValueMat(0,0) = bc["Value1"][0][0];
            bcValueMat(0,1) = bc["Value1"][0][1];
            bcValueMat(1,0) = bc["Value1"][1][0];
            bcValueMat(1,1) = bc["Value1"][1][1];
            bcValues1[bc["matId"]] = bcValueMat;
        }
    }


    // Static condensation flag (optional, default false = full system).
    this->fCondensed = condensedInput && fHybridType;

    // Create and Set-Up Approximation Spaces
    TPZH1ApproxCreator approxCreator(fGmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(fHybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard); // EStandard, EStandardSquared, ESemi
        approxCreator.SetHybridizeBoundary();
        approxCreator.SetShouldCondense(fCondensed);
    }
    else {
        approxCreator.SetHybridType(HybridizationType::ENone);
        approxCreator.SetShouldCondense(false);
    }
    // Rigid-body spaces make the element averages (mean displacement and rotation) the non-condensed unknowns
    approxCreator.IsRigidBodySpaces() = fCondensed;
    approxCreator.SetDefaultOrder(pOrder);
    approxCreator.SetExtraInternalOrder(internalOrder);


    // In-Situ State Stress / Body Forces
    TPZVec<STATE> fForces(3, 0.0);
    STATE pp = fInputFile["InSitu_Stress"]["Pore-Pressure"];
    STATE fxf = fInputFile["InSitu_Stress"]["Sigma_H"]; 
    STATE fyf = fInputFile["InSitu_Stress"]["Sigma_v"];
    STATE fzf = fInputFile["InSitu_Stress"]["Sigma_h"]; 
    fForces[0] = fxf;
    fForces[1] = fyf;
    fForces[2] = fzf;

    int planestrain = 0; 
    int planestress = 1;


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


    // Optional lumped mass (H1 only, linear elements; see TPZDynamicElasticity::SetLumpedMass)
    const bool lumpedMass = SimulationFlag(fInputFile, "LumpedMass");
    if(lumpedMass && fHybridType){
        PZError << "CreateCompMesh: \"LumpedMass\" is only implemented for the H1 materials (ApproximationType = 0)\n";
        DebugStop();
    }

    // Add materials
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

    // Add boundary conditions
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
        //CompMeshName = "CompMesh_Hyb";
    }
    else{ 
        cmesh = approxCreator.CreateClassicH1ApproximationSpace();
        //CompMeshName = "CompMesh_H1";
    }

    int LagMatId = approxCreator.HybridData().fLagrangeMatId;

    int WrapMatId = approxCreator.HybridData().fWrapMatId;

    // Keep the condensed element matrices
    int64_t nCondensedEls = 0;
    if(fCondensed){
        for(TPZCompEl *cel : cmesh->ElementVec()){ //Loop over the condensed elements:
            auto *cond = dynamic_cast<TPZCondensedCompElT<STATE> *>(cel);
            if(!cond) continue;
            // Storage must be fully sized: (a) never sized -> Dim0 = Dim1 = 0;
            // (b) shrunk by an earlier assembly with keepmatrix = false -> K00 is 0x0 while Dim0 keeps its value
            if(cond->Matrix().Dim0() + cond->Matrix().Dim1() == 0 ||
               cond->Matrix().K00()->Rows() != cond->Matrix().Dim0()) DebugStop();
            cond->SetKeepMatrix(true);
            nCondensedEls++;
        }
        if(nCondensedEls == 0) DebugStop();
    }

    // Equation counts: global (solved) equations vs all equations (including condensed ones)
    {
        constexpr int avSolLagrangeLevel = 4; // TPZH1ApproxCreator::EAvSol (protected enum)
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
    std::map<int,REAL> Elas; // matId --> Elas
    std::map<int,REAL> nu; // matId --> nu
    std::map<int,REAL> rho; // matId --> rho
    std::map<int,REAL> Section; // matId --> SectionArea

    std::map<int,TPZManVector<double, 3>> preStress; 
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs; // matId --> HasForcingFunc
    std::map<int,int> bcHyb; // matId --> ShouldHybridize
    std::map<int,int> bcTypes; // matId --> Type
    std::map<int,TPZManVector<double, 2>> bcNormal; // matId --> unit normal to the surface
    std::map<int,TPZFMatrix<REAL>> bcValues1; // matId --> Value1
    std::map<int,TPZManVector<STATE, 2>> bcValues2; // matId --> Value2
    TPZFMatrix<STATE> bcValueMat(2,2,1.0);
    TPZManVector<STATE, 2>  bcValueVec = {0.0, 0.0};
    TPZManVector<STATE, 2>  bcNormalVec = {0.0, 0.0};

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
        fStoreMatIds.insert(bcId);
        bcForcingFuncs[bc["matId"]] = bc["ForcingFunction"];
        bcHyb[bc["matId"]] = bc["HybridizeBC"];
        bcTypes[bc["matId"]] = bc["Type"];
        bcValueVec[0] = bc["Value2"][0];
        bcValueVec[1] = bc["Value2"][1];
        bcValues2[bc["matId"]] = bcValueVec;
        if(bc.find("normal") != bc.end()){
            bcNormalVec[0] = bc["normal"][0];
            bcNormalVec[1] = bc["normal"][1];
            bcNormal[bc["matId"]] = bcNormalVec;
        }
        if(bc.find("Value1") != bc.end()){
            bcValueMat(0,0) = bc["Value1"][0][0];
            bcValueMat(0,1) = bc["Value1"][0][1];
            bcValueMat(1,0) = bc["Value1"][1][0];
            bcValueMat(1,1) = bc["Value1"][1][1];
            bcValues1[bc["matId"]] = bcValueMat;
        }
    }


    // Create and Set-Up Approximation Spaces
    STATE pp = 0.0;
    STATE fxf = 0.0; 
    STATE fyf = 0.0;

    int planestrain = 0; 
    int planestress = 1;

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


    // 1D: a BC with "ForcingFunction" needs the load-function flag on the volume
    // material, otherwise TPZElasticity1D::ContributeBC calls DebugStop() for Neumann BCs.
    // (2D/hybrid keep their previous behaviour: there the flag changes how the
    // forcing function is interpreted.)
    bool anyBCLoadFunc = false;
    for(auto &it : bcForcingFuncs) if(it.second) anyBCLoadFunc = true;

    // Optional lumped mass (H1 only, linear elements; see TPZDynamicElasticity::SetLumpedMass)
    const bool lumpedMass = SimulationFlag(fInputFile, "LumpedMass");
    if(lumpedMass && fHybridType){
        PZError << "CreateGeneralCompMesh: \"LumpedMass\" is only implemented for the H1 materials (ApproximationType = 0)\n";
        DebugStop();
    }

    // Create and Add materials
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

    // Add boundary conditions
    //! I do not know how to set bcLoadFunc yet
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
    step.SetDirect(ELU); // Cholesky?
    an->SetSolver(step);
    
    this->fAnalysis = an;

    return fAnalysis;
}

void DynamicSimulation::SetAssemblyMode(AssemblyMode mode, bool useMassBCPenalty){

    // Dispatch on the actual material type for each volume.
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
    // If computing initial acceleration, temporarily suppress interface contributions in Stiff mode.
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
    this->fDampMatrix->Zero(); //! Not included in the system yet

    // Restore the saved interface multipliers to original sign and magnitude.
    for (const auto &matInt : savedMultipliers) {
        matInt.first->SetMultiplier(matInt.second);
    }

    savedMultipliers.clear();

    SetAssemblyMode(AssemblyMode::EMass, compInitAcceleration);
    // Temporarily suppress interface contributions in mass mode.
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

    // Restore the saved interface multipliers to original sign and magnitude.
    for (const auto &matInt : savedMultipliers) {
        matInt.first->SetMultiplier(matInt.second);
    }

    SetAssemblyMode(AssemblyMode::EStiff);
}



void DynamicSimulation::SetInitialDisplacement(){

    const int approxType = fInputFile["Simulation"]["ApproximationType"];
    const bool useFunction = SimulationFlag(fInputFile, "InitialConditionFunc");
    const bool useStatic = SimulationFlag(fInputFile, "SolveStaticProblem");

    // Hybrid (full system): u0 is the vector the driver left in the analysis (static or user loaded), or zero
    if(approxType != 0){
        fDisplacement = fAnalysis->Solution();
        if(!useFunction && !useStatic) fDisplacement.Zero();
        return;
    }

    // H1: projection of the initial displacement function, the static solution, or zero.
    // Both at once is ambiguous (a static state plus a function): not allowed.
    if(useFunction && useStatic){
        PZError << "SetInitialDisplacement: \"InitialConditionFunc\" and \"SolveStaticProblem\" are both true; "
                << "choose one initial displacement (function or static solution)\n";
        DebugStop();
    }
    if(useFunction){
        if(!fInitialDisplacementFunction){
            PZError << "SetInitialDisplacement: \"InitialConditionFunc\" is true but no initial displacement was given "
                    << "(input \"InitialConditions\":{\"Displacement\"} or SetInitialDisplacementFunction)\n";
            DebugStop();
        }
        fDisplacement = ProjectFunctionH1(fInitialDisplacementFunction, InitialConditions::ProjectionTarget::EDisplacement);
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

    // H1: projection of the initial velocity function if given; otherwise (and for the hybrid full system) zero
    if(approxType == 0 && fInitialVelocityFunction){
        this->fVelocity = ProjectFunctionH1(fInitialVelocityFunction, InitialConditions::ProjectionTarget::EVelocity);
        return;
    }
    this->fVelocity = fAnalysis->Solution();
    fVelocity.Zero();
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

void DynamicSimulation::SetLoadFunction(LoadFunction load) {

    this->fLoadFunction = load;
}

void DynamicSimulation::SetLoadFunctionBC(LoadFunctionBC load) {

    this->fLoadFunctionBC = load;
}

void DynamicSimulation::Initialize(){

    ReadInitialConditions(); // initial displacement/velocity functions from the input (if any)

    // Condensed hybrid mesh: initial state and effective system on the condensed system
    if(fCondensed){
        InitializeCondensed();             // U0 (with the physical lambda0), V0, A0
        SetupCondensedEffectiveSystem();   // K + c0 M, assembled and factored once
        GenerateOutFile();
        fVtkSeries["files"] = json::array();
        return;
    }

    if (fNSteps == 0) fNSteps = fInputFile["Simulation"]["NumSteps"]; // In case not assigned 
    if (fDt == 0.0) fDt = fInputFile["Simulation"]["TimeStep"]; // In case not assigned 
    SetInitialDisplacement();
    SetInitialVelocity();
    // this->fLoadVector = fAnalysis->Rhs();
    this->fCurrentTime = 0.0;
    CalculateInitialAcceleration(); 
    CalculateEffSystem();
    GenerateOutFile(); 
    fVtkSeries["files"] = json::array(); 
}

void DynamicSimulation::SolveStaticProblem(){
    
    if (SimulationFlag(fInputFile, "SolveStaticProblem")){
        const bool isH1 = (fInputFile["Simulation"]["ApproximationType"] == 0);
        const STATE savedTime = fCurrentTime;
        if(isH1){
            fCurrentTime = 0.; // the static state is the initial state: loads at t = 0
            // New matrix: with MKL a reused Pardiso matrix stays flagged as decomposed and keeps the old factorization
            fAnalysis->MatrixSolver<STATE>().ResetMatrix();
        }
        SetAssemblyMode(AssemblyMode::EStiff);
        fAnalysis->Assemble();
        fAnalysis->Solve();
        fAnalysis->LoadSolution();
        if(isH1){
            // Stored for SetInitialDisplacement (H1 path); the hybrid paths read the analysis/mesh state
            fStaticSolution = fAnalysis->Solution();
            fStaticSolved = true;
            fCurrentTime = savedTime;
        }
        //fCmesh->TransferMultiphysicsSolution(); //? Is this necessary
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

void DynamicSimulation::CalculateEffSystem(){
    
    #ifdef PZ_USING_MKL
    using EffectiveMatrix = TPZSYsmpMatrixPardiso<STATE>; // matrix sparse storage, arithmetic, factorization and solution operations that direct solver needs.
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

    mult = fGamma / (fBeta * fDt); // K + M/(beta dt^2) + gamma/(beta dt) C
    fDampMatrix->MultiplyByScalar(mult, resC);

    fStiffMatrix->MultiplyByScalar(1.0, resK);

    resK.Add(resM, resA);

    resA.Add(resC, resEff);

    this->fEffectiveSys = new EffectiveMatrix(resEff); // dynamically allocated copy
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

    // std::string name = "GK = "; 
    // fStiffMatrix->Print(name.c_str(), std::cout, EMathematicaInput);
    // name = "GM = "; 
    // fMassMatrix->Print(name.c_str(), std::cout, EMathematicaInput);
    // name = "U0 = "; 
    // fDisplacement.Print(name.c_str(), std::cout, EMathematicaInput);

    fStiffMatrix->Multiply(fDisplacement, Ku);
    //Ku.AddContribution(0, 0, *fStiffMatrix, 0, fDisplacement, 0, 1.0);
    //fDampMatrix->Multiply(fVelocity, Cv);

    fAnalysis->Rhs() = fLoadVector - Ku; // f(0) - Ku_0


    fAnalysis->Solve(); // M a_0 = f(0) - Ku_0
    fAnalysis->LoadSolution();
    this->fAcceleration = fAnalysis->Solution();

    // Static initial state: the bar/body is in equilibrium, so a0 must vanish. Compare with M^-1 f (same factored M).
    const bool staticStart = SimulationFlag(fInputFile, "SolveStaticProblem") && !SimulationFlag(fInputFile, "InitialConditionFunc");
    if(staticStart){
        auto maxAbs = [](const TPZFMatrix<STATE> &v){
            REAL m = 0.;
            for(int64_t i = 0; i < v.Rows(); i++) m = std::max(m, (REAL)std::abs(v.GetVal(i, 0)));
            return m;
        };
        fAnalysis->Rhs() = fLoadVector;
        fAnalysis->Solve(); // M a_ref = f(0)
        const REAL a0 = maxAbs(fAcceleration);
        const REAL aRef = maxAbs(fAnalysis->Solution());
        fAnalysis->LoadSolution(fAcceleration); // leave a0 in the analysis and mesh, as before the check
        std::cout << "Static initial state: max|a0| = " << a0 << " (max|M^-1 f| = " << aRef << ")\n";
        if(a0 > 1.e-8 * aRef){
            std::cout << "WARNING: the static initial state is not in equilibrium with the loads at t = 0\n";
        }
    }
}

void DynamicSimulation::CalculateInitialAccelerationHybrid(){

    if(fCondensed) DebugStop(); // the condensed path computes a0 in InitializeCondensed()

    // Equation -> atomic space (full hybrid mesh: 0 = lambda, 1 = u)
    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    constexpr int lambdaSpace = 0;
    const int64_t neq = space.size();
    if(fDisplacement.Rows() != neq) DebugStop();

    // [M + B^T, B] (a0, lambda0) = f(0) + prestress - K u0, with the BC penalties kept and the constraint rhs
    // chosen by BC type (see TPZDynamicHybridElasticity2D::ContributeBCConstrainedMass)
    SetFullSolution(fDisplacement); // EInitialAcceleration reads u0 and grad u0 from the displacement mesh
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EInitialAcceleration);
    fAnalysis->MatrixSolver<STATE>().ResetMatrix(); // new matrix, factored afresh
    fAnalysis->Assemble();
    fAnalysis->Solve();
    TPZFMatrix<STATE> A0 = fAnalysis->Solution();
    if(A0.Rows() != neq) DebugStop();

    // The lambda slots hold the physical traction at t = 0: they go to U0. Lambda has no acceleration.
    for(int64_t i = 0; i < neq; i++){
        if(space[i] != lambdaSpace) continue;
        fDisplacement(i, 0) = A0(i, 0);
        A0(i, 0) = 0.;
    }
    this->fAcceleration = A0;

    // Leave the mesh holding u0 and the materials in stiffness mode
    SetFullSolution(fDisplacement);
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);

    const char *names[2] = {"lambda", "u"};
    auto print = [&](const char *tag, const TPZFMatrix<STATE> &U){
        TPZManVector<REAL, 4> n = NormBySpace(U);
        std::cout << "  max|" << tag << "| :";
        for(int k = 0; k < n.size() && k < 2; k++) std::cout << "  " << names[k] << " = " << n[k];
        std::cout << "\n";
    };
    std::cout << "\n------------- Full hybrid initial state -------------\n";
    print("U0", fDisplacement);
    print("A0", fAcceleration);
    std::cout << "(lambda in U0 is the physical traction at t = 0 from the a0 solve)\n";
    std::cout << "-----------------------------------------------------\n\n";
}

void DynamicSimulation::CalculateEquilibrium(TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred) {

    TPZFMatrix<STATE> Mu = u_pred;
    Mu.Zero();
    TPZFMatrix<STATE> Cv(u_pred.Rows(), 1, 0.);
    TPZFMatrix<STATE> resU;

    REAL mult = 1. / (fBeta * fDt * fDt);
    u_pred.MultiplyByScalar(mult, resU);
    // Multiply in the matrix's own storage (AddContribution would convert M into a dense temporary every step)
    fMassMatrix->Multiply(resU, Mu);

    // Damping: C (gamma/(beta dt) u_pred - v_pred)
    TPZFMatrix<STATE> resV = u_pred * (fGamma / (fBeta * fDt)) - v_pred;
    fDampMatrix->Multiply(resV, Cv);

    fAnalysis->Rhs() = fLoadVector + Mu + Cv;
    fAnalysis->MatrixSolver<STATE>().SetMatrix(fEffectiveSys);

    fAnalysis->Solve(); // Aeff u_next = f(n+1) + M u_pred/(beta dt^2) + C (gamma/(beta dt) u_pred - v_pred)
    fAnalysis->LoadSolution();
    u_next = fAnalysis->Solution();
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

void DynamicSimulation::NewmarkMethod(){

    if(!fCmesh || !fAnalysis) DebugStop();

    TPZFMatrix<STATE> u_pred = fDisplacement;
    TPZFMatrix<STATE> v_pred = fVelocity;
    TPZFMatrix<STATE> u_next = fDisplacement;
    TPZFMatrix<STATE> v_next = fVelocity;
    TPZFMatrix<STATE> a_next = fAcceleration;

    REAL dt = fDt;
    STATE t_next = fCurrentTime;

    SaveResults();
    PostProcessTimeStep(fInputFile["Dimension"], 0);
    
    for(int n = 0; n < fNSteps; n++){

        t_next = (n + 1)*dt;
        SetCurrentTime(t_next);

        std::cout << "Starting step " << n+1 << "\n";

        // Predict displacement and velocity
        CalculatePredictions(u_pred, v_pred);

        // Solve equilibrium for the next displacement with the Effective System
        if(fCondensed){
            CalculateEquilibriumCondensed(u_next, u_pred); // rhs and back-substitution on the condensed system
        }
        else{
            this->fAnalysis->AssembleResidual(); //Materials are in stiffness mode, Assemble only the load vector at the updated time.
            this->fLoadVector = fAnalysis->Rhs();

            CalculateEquilibrium(u_next, u_pred, v_pred);
        }

        // Compute next acceleration and velocity
        CorrectPredictions(a_next, v_next, u_next, u_pred, v_pred);
        if(fCondensed){ // lambda and g are algebraic: no velocity or acceleration
            ZeroMultiplierSlots(a_next);
            ZeroMultiplierSlots(v_next);
        }

        // Update vectors
        this->fDisplacement = u_next;
        this->fVelocity = v_next;
        this->fAcceleration = a_next;
        
        // Save/Store results
        SaveResults();
        PostProcessTimeStep(fInputFile["Dimension"], n+1); 
    }
}

void DynamicSimulation::GenerateOutFile(const std::string& filename){
    std::string dispFileName = "Displacement-Solution.txt";
    std::string velFileName = "Velocity-Solution.txt";
    std::string accelFileName = "Acceleration-Solution.txt";

    std::ofstream results_out(dispFileName);

    this->fSolutionFile = new std::ofstream(dispFileName);
}

void DynamicSimulation::SaveResults(){

    auto &disp_sol = fDisplacement; //fAnalysis->Solution();

    std::string currentTime = "Simulation Time : " + std::to_string(fCurrentTime); 
    disp_sol.Print(currentTime.c_str(), *fSolutionFile);
    fSolutionFile->flush();

	std::pair<STATE, TPZFMatrix<STATE>> mypair;
	mypair.first = fCurrentTime;
	mypair.second = fDisplacement;
    fSavedSolutionVec.push_back(mypair);
}

void DynamicSimulation::PostProcessTimeStep(int dimToPost, int step) {

    auto start_time = std::chrono::steady_clock::now();
    if(fCondensed){
        SetFullSolution(fDisplacement); // full vector: copy and transfer, no recomputation of the condensed unknowns
    }
    else{
        fAnalysis->LoadSolution(fDisplacement);
        fCmesh->TransferMultiphysicsSolution(); // the VTK output reads the atomic meshes (LoadSolution alone leaves the last solved vector there)
    }

    const std::string plotfile = fInputFile["MeshName"];
    const int vtkRes = fInputFile["Resolution"];
    TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
    if(fInputFile["Dimension"] == 1){
        fields.clear();
        fields = {"Displacement", "Strain", "Stress"};
    }
    auto vtk = TPZVTKGenerator(fCmesh, fields, plotfile, vtkRes, dimToPost);
    vtk.SetStep(step);
    int nthreads = 0; //!Hard coded
    vtk.SetNThreads(nthreads);
    vtk.Do();

    const std::string vtkFilename = plotfile + "." + std::to_string(step) + ".vtk";
    
    fVtkSeries["files"].push_back({
                                {"name", vtkFilename},
                                {"time", fCurrentTime}
                                });

    std::ofstream seriesFile(plotfile + ".vtk.series");
    seriesFile << fVtkSeries.dump(2); // converts the JSON object into a string, using 2 spaces for indentation
    
    auto total_time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - start_time).count() / 1000.;
    //std::cout << "Total time post process = " << total_time << " seconds" << std::endl;
}

void DynamicSimulation::SetFullSolution(const TPZFMatrix<STATE> &U){

    TPZFMatrix<STATE> &sol = fCmesh->Solution();
    if(U.Rows() != sol.Rows() || U.Cols() != sol.Cols()) DebugStop(); // must be a full vector (all equations)
    sol = U;
    // Copies the multiphysics vector to the atomic meshes, connect by connect (no uncondensing)
    fCmesh->TransferMultiphysicsSolution(); // copies the multiphysics vector into the per-space meshes connect by connect.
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

    // Multiphysics connects are ordered by atomic space: the connects of active space i follow those of the previous
    // active space (same convention as TPZMultiphysicsCompMesh::LoadSolutionFromMeshes)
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
                if(space[ieq] != -1) DebugStop(); // equation claimed by two connects
                space[ieq] = isp;
                condensed[ieq] = c.IsCondensed() ? 1 : 0;
            }
        }
        firstConnect += ncon;
    }
    if(firstConnect != mp->NConnects()) DebugStop(); // connects that belong to no atomic space
}

TPZManVector<REAL, 4> DynamicSimulation::NormBySpace(const TPZFMatrix<STATE> &U) const{

    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    if(U.Rows() != space.size()) DebugStop();

    auto *mp = dynamic_cast<TPZMultiphysicsCompMesh *>(fCmesh);
    TPZManVector<REAL, 4> norms(mp->MeshVector().size(), 0.);
    for(int64_t i = 0; i < U.Rows(); i++){
        if(space[i] < 0) continue;
        norms[space[i]] = std::max(norms[space[i]], (REAL)std::abs(U.GetVal(i, 0)));
    }
    return norms;
}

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

TPZFMatrix<STATE> DynamicSimulation::ProjectFunctionH1(const InitialFunction &w, InitialConditions::ProjectionTarget target){

    if(!w) DebugStop();
    if(!fCmesh || !fAnalysis) DebugStop();

    // Sets the projection mode (and function) on every volume material: H1 dynamic materials only
    // (the target decides the Dirichlet values of the projection)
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

    // An initial condition: the BC load functions are evaluated at t = 0
    const STATE savedTime = fCurrentTime;
    fCurrentTime = 0.;

    CheckDirichletCompatibility(w, target);

    // New matrix: with MKL a reused Pardiso matrix stays flagged as decomposed and keeps the old factorization
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    fAnalysis->Solve();
    fAnalysis->LoadSolution();
    TPZFMatrix<STATE> W = fAnalysis->Solution();

    fCurrentTime = savedTime;
    setMode(false, InitialFunction()); // back to stiffness mode; the function is released
    return W;
}

void DynamicSimulation::CheckDirichletCompatibility(const InitialFunction &w, InitialConditions::ProjectionTarget target) const{

    const bool displacement = (target == InitialConditions::ProjectionTarget::EDisplacement);
    REAL mismatch = 0., reference = 0.;
    int nDirichletEls = 0;

    for(TPZCompEl *cel : fCmesh->ElementVec()){
        if(!cel || !cel->Reference()) continue;
        auto *bc = dynamic_cast<TPZBndCondT<STATE> *>(cel->Material());
        if(!bc) continue;
        const int type = bc->Type();
        if(type != 0 && type != 3) continue;
        nDirichletEls++;

        const int nstate = bc->Material()->NStateVariables();
        TPZGeoEl *gel = cel->Reference();
        std::unique_ptr<TPZIntPoints> rule(gel->CreateSideIntegrationRule(gel->NSides() - 1, 10));
        TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.), x(3, 0.);
        TPZFNMatrix<9, REAL> jac, axes, jacinv;
        REAL detjac = 1., weight = 0.;

        for(int ip = 0; ip < rule->NPoints(); ip++){
            rule->Point(ip, qsi, weight);
            gel->Jacobian(qsi, jac, axes, detjac, jacinv);
            gel->X(qsi, x);
            const REAL dw = weight * std::abs(detjac);

            TPZManVector<STATE, 3> wx(3, 0.), wD(3, 0.);
            w(x, wx);
            if(type == 0 && displacement){
                if(bc->HasForcingFunctionBC()){
                    TPZFNMatrix<9, STATE> dummy(nstate, nstate, 0.);
                    TPZManVector<STATE, 3> val(nstate, 0.);
                    bc->ForcingFunctionBC()(x, val, dummy);
                    for(int s = 0; s < nstate; s++) wD[s] = val[s];
                }
                else{
                    for(int s = 0; s < nstate; s++) wD[s] = bc->Val2()[s];
                }
            }
            if(type == 0){
                for(int s = 0; s < nstate; s++){
                    mismatch += dw * (wx[s] - wD[s]) * (wx[s] - wD[s]);
                    reference += dw * (wx[s]*wx[s] + wD[s]*wD[s]);
                }
            }
            else{ // type 3: only the constrained direction, whose prescribed value is 0
                STATE wn = 0.;
                for(int s = 0; s < nstate; s++) wn += wx[s] * bc->Val2()[s];
                mismatch += dw * wn * wn;
                for(int s = 0; s < nstate; s++) reference += dw * wx[s] * wx[s];
            }
        }
    }

    if(nDirichletEls == 0) return;
    const REAL absErr = std::sqrt(mismatch);
    const REAL relErr = (reference > 0.) ? absErr / std::sqrt(reference) : 0.;
    std::cout << "Initial " << (displacement ? "displacement" : "velocity")
              << ": mismatch with the Dirichlet values = " << absErr << " (relative " << relErr << ")\n";
    if(relErr > 1.e-8){
        std::cout << "WARNING: the initial " << (displacement ? "displacement" : "velocity")
                  << " function does not match the Dirichlet values; the projection imposes the Dirichlet values.\n";
    }
}

TPZFMatrix<STATE> DynamicSimulation::ProjectFunction(const InitialFunction &w, TPZDynamicHybridElasticity2D::ProjectionTarget target){

    if(!w) DebugStop();
    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        if(!matVol) DebugStop();
        matVol->SetProjectionFunction(w, target);
    }
    // [M + coupling] (u, g, r) + B^T lambda = M w, with the Dirichlet values of the projected quantity
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EProjection);
    // New matrix: with MKL a reused Pardiso matrix stays flagged as decomposed and keeps the old factorization
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();
    fAnalysis->Solve(); // uncondenses with the projection rhs and transfers to the atomic meshes
    return GetFullSolution();
}

void DynamicSimulation::InitializeCondensed(){

    if(!fCondensed) DebugStop(); // the full-system path uses Initialize()

    if (fNSteps == 0) fNSteps = fInputFile["Simulation"]["NumSteps"]; // In case not assigned
    if (fDt == 0.0) fDt = fInputFile["Simulation"]["TimeStep"]; // In case not assigned
    this->fCurrentTime = 0.0; // the load functions read fCurrentTime: f and t at t = 0

    // Optional input flags (bool or int, default false)
    auto flag = [this](const char *key){ return SimulationFlag(fInputFile, key); };

    // Equation -> atomic space. Rigid-body spaces: 0 = lambda, 1 = u, 2 = g, 3 = r
    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    if(dynamic_cast<TPZMultiphysicsCompMesh *>(fCmesh)->MeshVector().size() != 4) DebugStop();
    constexpr int lambdaSpace = 0;
    const int64_t neq = space.size();

    // 1. Initial displacement 
    TPZFMatrix<STATE> U0(neq, 1, 0.);
    std::string u0Source = "zero";
    if(flag("SolveStaticProblem")){
        U0 = GetFullSolution(); // static solution left in the mesh by SolveStaticProblem
        u0Source = "static solution";
    }
    else if(flag("InitialConditionFunc")){
        if(!fInitialDisplacementFunction){
            PZError << "InitializeCondensed: \"InitialConditionFunc\" is true but no function was given (SetInitialDisplacementFunction)\n";
            DebugStop();
        }
        U0 = ProjectFunction(fInitialDisplacementFunction, TPZDynamicHybridElasticity2D::ProjectionTarget::EDisplacement); // its lambda is not physical: replaced below
        u0Source = "projection of the initial displacement function";
    }

    // 2. Initial velocity
    TPZFMatrix<STATE> V0(neq, 1, 0.);
    std::string v0Source = "zero";
    if(fInitialVelocityFunction){
        V0 = ProjectFunction(fInitialVelocityFunction, TPZDynamicHybridElasticity2D::ProjectionTarget::EVelocity);
        v0Source = "projection of the initial velocity function";
    }
    ZeroMultiplierSlots(V0);

    // 3. Initial acceleration and physical lambda0: [M + coupling] a0 + B^T lambda0 = f(0) + prestress - K u0
    SetFullSolution(U0); // EInitialAcceleration reads u0 and grad u0 from the displacement mesh
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EInitialAcceleration);
    fAnalysis->MatrixSolver<STATE>().ResetMatrix(); // new matrix, factored afresh (see ProjectFunction)
    fAnalysis->Assemble();
    fAnalysis->Solve();
    TPZFMatrix<STATE> A0 = GetFullSolution();
    ZeroMultiplierSlots(U0);
    for(int64_t i = 0; i < neq; i++){
        if(space[i] == lambdaSpace) U0(i, 0) = A0(i, 0); // traction at t = 0
    }
    ZeroMultiplierSlots(A0);

    this->fDisplacement = U0;
    this->fVelocity = V0;
    this->fAcceleration = A0;

    // 4. Leave the mesh holding u0 and the materials in stiffness mode
    SetFullSolution(fDisplacement);
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);

    const char *names[4] = {"lambda", "u", "g", "r"};
    auto print = [&](const char *tag, const TPZFMatrix<STATE> &U){
        TPZManVector<REAL, 4> n = NormBySpace(U);
        std::cout << "  max|" << tag << "| :";
        for(int k = 0; k < n.size(); k++) std::cout << "  " << names[k] << " = " << n[k];
        std::cout << "\n";
    };
    std::cout << "\n------------- Condensed initial state -------------\n";
    std::cout << "u0 : " << u0Source << "\n" << "v0 : " << v0Source << "\n";
    print("U0", fDisplacement);
    print("V0", fVelocity);
    print("A0", fAcceleration);
    std::cout << "(lambda in U0 is the physical traction at t = 0 from the a0 solve)\n";
    std::cout << "---------------------------------------------------\n\n";
}

// Sum of squares of the stored matrix entries: changes when the matrix is reassembled with other values
static STATE MatrixFingerprint(TPZMatrix<STATE> *mat){
    STATE sum = 0.;
    if(auto *sparse = dynamic_cast<TPZSYsmpMatrix<STATE> *>(mat)){
        TPZVec<STATE> &A = sparse->A();
        for(int64_t i = 0; i < A.NElements(); i++) sum += A[i] * A[i];
    }
    else if(auto *full = dynamic_cast<TPZFMatrix<STATE> *>(mat)){ // non-MKL builds
        for(int64_t i = 0; i < full->Rows(); i++){
            for(int64_t j = 0; j < full->Cols(); j++) sum += full->GetVal(i, j) * full->GetVal(i, j);
        }
    }
    else {
        DebugStop();
    }
    return sum;
}

void DynamicSimulation::SetupCondensedEffectiveSystem(){

    if(!fCondensed) DebugStop(); // the full-system path uses CalculateEffSystem()
    if(fDt <= 0.){
        PZError << "SetupCondensedEffectiveSystem: the time step is not set\n";
        DebugStop();
    }

    // 1. c0 = 1/(beta dt^2) on every volume material, EEffective mode (no damping: C = 0)
    const REAL c0 = 1. / (fBeta * fDt * fDt);
    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        if(!matVol) DebugStop();
        matVol->SetEffectiveMassFactor(c0);
    }
    SetHybridAssemblyMode(TPZDynamicHybridElasticity2D::AssemblyMode::EEffective);

    // 2. Assemble into a new matrix (see ProjectFunction). Each condensed element condenses its effective matrix
    //    and keeps its factored internal block. The rhs uses whatever is in the mesh and is not used.
    fAnalysis->MatrixSolver<STATE>().ResetMatrix();
    fAnalysis->Assemble();

    // 3. Every condensed element must hold its factored internal block (needs KeepMatrix, see CreateCompMesh)
    int64_t nCondensedEls = 0;
    for(TPZCompEl *cel : fCmesh->ElementVec()){
        auto *cond = dynamic_cast<TPZCondensedCompElT<STATE> *>(cel);
        if(!cond) continue;
        auto &red = cond->Matrix();
        if(red.Dim0() == 0 || red.K00()->Rows() != red.Dim0() || red.K00()->IsDecomposed() == ENoDecompose){
            PZError << "SetupCondensedEffectiveSystem: condensed element " << cel->Index()
                    << " does not keep its factored internal block (KeepMatrix off?)\n";
            DebugStop();
        }
        nCondensedEls++;
    }
    if(nCondensedEls == 0) DebugStop();

    // 4. Factor once, with the solver's own decomposition type
    fAnalysis->MatrixSolver<STATE>().Decompose();
    TPZAutoPointer<TPZMatrix<STATE>> mat = fAnalysis->MatrixSolver<STATE>().Matrix();
    if(!mat || mat->IsDecomposed() == ENoDecompose) DebugStop();

    // 5. Guards, checked by CheckCondensedEffectiveSystem
    fCondensedEffMatrix = mat;
    fCondensedEffC0 = c0;
    fCondensedEffDt = fDt;
    fCondensedEffFingerprint = MatrixFingerprint(mat.operator->());

    std::cout << "\n----------- Condensed effective system -----------\n";
    std::cout << "K + c0 M, c0 = 1/(beta dt^2)  : " << c0 << "  (dt = " << fDt << ", beta = " << fBeta << ", no damping)\n";
    std::cout << "Global equations (factored)   : " << mat->Rows() << "\n";
    std::cout << "Condensed elements            : " << nCondensedEls << " (factored internal blocks kept)\n";
    std::cout << "--------------------------------------------------\n\n";
}

void DynamicSimulation::CheckCondensedEffectiveSystem() const{

    auto fail = [](const char *why){
        PZError << "CheckCondensedEffectiveSystem: " << why << " (call SetupCondensedEffectiveSystem again)\n";
        DebugStop();
    };
    if(!fCondensedEffMatrix) fail("the effective system was not set up");

    TPZAutoPointer<TPZMatrix<STATE>> mat = fAnalysis->MatrixSolver<STATE>().Matrix();
    if(mat.operator->() != fCondensedEffMatrix.operator->()) fail("the solver holds another matrix");
    if(mat->IsDecomposed() == ENoDecompose) fail("the effective matrix is not factored");
    if(MatrixFingerprint(mat.operator->()) != fCondensedEffFingerprint) fail("the effective matrix was reassembled with other values");
    if(fDt != fCondensedEffDt) fail("the time step changed");

    for(int Id : fVolElsIds){
        auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
        if(!matVol) DebugStop();
        if(matVol->GetAssemblyMode() != TPZDynamicHybridElasticity2D::AssemblyMode::EEffective ||
           matVol->EffectiveMassFactor() != fCondensedEffC0){
            fail("a volume material is not in EEffective mode with the setup c0");
        }
    }
}

void DynamicSimulation::CalculateEquilibriumCondensed(TPZFMatrix<STATE> &u_next, const TPZFMatrix<STATE> &u_pred){

    SetFullSolution(u_pred);          // EEffective reads u_pred from the displacement mesh (c0 M u_pred)
    CheckCondensedEffectiveSystem();  
    fAnalysis->AssembleResidual();    // f(t_{n+1}) + prestress + c0 M u_pred, condensed with the kept element blocks
    fAnalysis->Solve();               // back-substitution; recovers u and g in the elements and transfers to the atomic meshes
    u_next = GetFullSolution();
}

void DynamicSimulation::ZeroMultiplierSlots(TPZFMatrix<STATE> &U) const{

    // Spaces: 0 = lambda, 1 = u, 2 = g, 3 = r
    if(dynamic_cast<TPZMultiphysicsCompMesh *>(fCmesh)->MeshVector().size() != 4) DebugStop();
    TPZManVector<int, 100> space, condensed;
    EquationSpaceMap(space, condensed);
    if(U.Rows() != space.size()) DebugStop();
    constexpr int lambdaSpace = 0, gSpace = 2;
    for(int64_t i = 0; i < U.Rows(); i++){
        if(space[i] == lambdaSpace || space[i] == gSpace) U(i, 0) = 0.;
    }
}
