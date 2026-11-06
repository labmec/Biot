#include "DynamicProblem.h"

#ifdef PZ_USING_MKL
#include "TPZSYSMPPardiso.h"
#endif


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

TPZCompMesh* DynamicSimulation::CreateCompMesh(){

    std::string fTestName = fInputFile["MeshName"];
    int fHybridType = fInputFile["Simulation"]["ApproximationType"];
    int Dim = fInputFile["Dimension"];
    int pOrder = fInputFile["Simulation"]["pOrder"];
    int internalOrder = fInputFile["Simulation"]["internalOrder"];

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


    // Create and Set-Up Approximation Spaces
    TPZH1ApproxCreator approxCreator(fGmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(fHybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard); // EStandard, EStandardSquared, ESemi
        approxCreator.SetHybridizeBoundary(); 
        approxCreator.SetShouldCondense(false); //! Check
    }
    else {
        approxCreator.SetHybridType(HybridizationType::ENone);
        approxCreator.SetShouldCondense(false);
    }
    approxCreator.IsRigidBodySpaces() = true; //! Check 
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


    // Add materials
    TPZElasticity2D *matLayer = nullptr;
    for(int layId : layerIds){
        if(fHybridType) {
            matLayer = new TPZDynamicHybridElasticity2D(layId, Elas[layId], nu[layId], rho[layId], fxf, fyf, pp, planestress);
        }
        else {
            matLayer = new TPZDynamicElasticity2D(layId, Elas[layId], nu[layId], rho[layId], fxf, fyf, pp, planestress);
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

void DynamicSimulation::SetAssemblyMode(AssemblyMode mode){

    int fHybridType = fInputFile["Simulation"]["ApproximationType"];

    // Set volume materials before assembling.
    for (int Id : fVolElsIds) {
        if(fHybridType){
            auto *matVol = dynamic_cast<TPZDynamicHybridElasticity2D *>(fCmesh->FindMaterial(Id));
            if (!matVol) DebugStop();

            matVol->SetAssemblyMode(mode == AssemblyMode::EMass
                                ? TPZDynamicHybridElasticity2D::AssemblyMode::EMass
                                : TPZDynamicHybridElasticity2D::AssemblyMode::EStiff);
        }
        else{
            auto *matVol = dynamic_cast<TPZDynamicElasticity2D *>(fCmesh->FindMaterial(Id));
            if (!matVol) DebugStop();

            matVol->SetAssemblyMode(mode == AssemblyMode::EMass
                                ? TPZDynamicElasticity2D::AssemblyMode::EMass
                                : TPZDynamicElasticity2D::AssemblyMode::EStiff);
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

    SetAssemblyMode(AssemblyMode::EMass);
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
    fAnalysis->Assemble();
    this->fMassMatrix = fAnalysis->MatrixSolver<STATE>().Matrix()->Clone();

    // Restore the saved interface multipliers to original sign and magnitude.
    for (const auto &matInt : savedMultipliers) {
        matInt.first->SetMultiplier(matInt.second);
    }

    if(!compInitAcceleration) {
        SetAssemblyMode(AssemblyMode::EStiff);
    }
}

void DynamicSimulation::SetInitialDisplacement(){ 

    if (fInputFile["Simulation"]["SolveStaticProblem"]){
        //FilterDisplacement(); //! marina Acho que não precisa
        fDisplacement = fAnalysis->Solution();
    }
    else{
        fDisplacement = fAnalysis->Solution();
        fDisplacement.Zero();
    }
}
    
void DynamicSimulation::SetInitialVelocity(){ 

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
    
    if (fInputFile["Simulation"]["SolveStaticProblem"]){
        SetAssemblyMode(AssemblyMode::EStiff);
        fAnalysis->Assemble();
        fAnalysis->Solve();
        fAnalysis->LoadSolution();
        //fCmesh->TransferMultiphysicsSolution(); //? Is this necessary
        std::string fSimulationName = fInputFile["MeshName"];
        const std::string plotfile = fSimulationName + "_Static";
        const int vtkRes = fInputFile["Resolution"];
        TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
        auto vtk = TPZVTKGenerator(fCmesh, fields, plotfile, vtkRes, 2);
        vtk.SetNThreads(0);
        vtk.Do();
    }
    else{
        return;
    }
}

void DynamicSimulation::CalculateEffSystem(){
    
    TPZFMatrix<STATE> resK;
    TPZFMatrix<STATE> resC;
    TPZFMatrix<STATE> resM;
    TPZFMatrix<STATE> resA;

    AssembleMatrices();

    REAL mult = 1. / (fBeta * fDt * fDt);
    fMassMatrix->MultiplyByScalar(mult, resM);

    mult = fGamma * fDt;
    fDampMatrix->MultiplyByScalar(mult, resC);

    fStiffMatrix->MultiplyByScalar(1.0, resK);

    resA = resK + resM + resC;

    this->fEffectiveSys = new TPZFMatrix<STATE>(resA); // dynamically allocated copy
}

void DynamicSimulation::CalculateInitialAcceleration(){

    TPZFMatrix<STATE> Ku = fDisplacement;
    Ku.Zero();
    TPZFMatrix<STATE> Cv;

    AssembleMatrices(true); 

    std::string name = "U0 = "; 
    fDisplacement.Print(name.c_str(), std::cout, EMathematicaInput);

    fStiffMatrix->Multiply(fDisplacement, Ku);
    //Ku.AddContribution(0, 0, *fStiffMatrix, 0, fDisplacement, 0, 1.0);
    //fDampMatrix->Multiply(fVelocity, Cv);

    fAnalysis->Rhs() = fLoadVector - Ku; // f(0) - Ku_0

    fAnalysis->Solve(); // M a_0 = f(0) - Ku_0
    fAnalysis->LoadSolution();
    this->fAcceleration = fAnalysis->Solution();

    // std::string name = "Displa = "; 
    // fDisplacement.Print(name.c_str(), std::cout);
    // name = "Accele = "; 
    // fAcceleration.Print(name.c_str(), std::cout);
}

void DynamicSimulation::CalculateEquilibrium(TPZFMatrix<STATE> &u_next, TPZFMatrix<STATE> &u_pred, TPZFMatrix<STATE> &v_pred) {

    TPZFMatrix<STATE> Mu = u_pred;
    Mu.Zero();
    TPZFMatrix<STATE> Cv;
    TPZFMatrix<STATE> resU;

    REAL mult = 1. / (fBeta * fDt * fDt);
    u_pred.MultiplyByScalar(mult, resU);
    //fMassMatrix->Multiply(resU, Mu);
    Mu.AddContribution(0, 0, *fMassMatrix, 0, resU, 0, 1.0);
    //fDampMatrix->Multiply(v_pred, Cv);

    fAnalysis->Rhs() = fLoadVector + Mu;
    fAnalysis->MatrixSolver<STATE>().SetMatrix(fEffectiveSys);

    fAnalysis->Solve(); // Aeff u_next = f(n+1) + M u_pred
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

    if (fNSteps == 0) fNSteps = fInputFile["Simulation"]["NumSteps"]; // In case not assigned 
    if (fDt == 0.0) fDt = fInputFile["Simulation"]["TimeStep"]; // In case not assigned 

    REAL dt = fDt;
    STATE t_next = fCurrentTime;

    SaveResults();
    PostProcessTimeStep(2, 0);
    
    for(int n = 0; n < fNSteps; n++){

        t_next = (n + 1)*dt;
        SetCurrentTime(t_next);

        std::cout << "Starting step " << n+1 << "\n";

        // Predict displacement and velocity
        CalculatePredictions(u_pred, v_pred);

        // Solve equilibrium for the next displacement with the Effective System
        this->fAnalysis->AssembleResidual(); //Materials are in stiffness mode, Assemble only the load vector at the updated time.
        this->fLoadVector = fAnalysis->Rhs();

        CalculateEquilibrium(u_next, u_pred, v_pred);
        
        // Compute next acceleration and velocity
        CorrectPredictions(a_next, v_next, u_next, u_pred, v_pred);

        // Update vectors
        this->fDisplacement = u_next;
        this->fVelocity = v_next;
        this->fAcceleration = a_next;
        
        // Save/Store results
        SaveResults();
        PostProcessTimeStep(2, n+1); 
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
    fAnalysis->LoadSolution(fDisplacement);

    const std::string plotfile = fInputFile["MeshName"];
    const int vtkRes = fInputFile["Resolution"];
    TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "PorePressure", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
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

void DynamicSimulation::FilterDisplacement(int condType){

    // Imposing 0 values at the LM in the initial solution vector
    // Imposing Dirichlet BCs directly in the cmesh solution vector
    fCmesh->Reference()->ResetReference();
    fCmesh->LoadReferences();

    int bcId = 0;
    int bcType = 0;
    TPZManVector<double, 3> bcValue;

    TPZFMatrix<STATE> &cmesh_sol = fCmesh->Solution();
    int nel = fGmesh->NElements();
    for (int el = 0; el < nel; el++)
    {
        TPZGeoEl *gel = fGmesh->Element(el);

        int elMatID = gel->MaterialId();

        if (fStoreMatIds.find(elMatID) == fStoreMatIds.end())
            continue;

        TPZCompEl *cel = gel->Reference();

        int64_t nConnects = cel->NConnects();

        int ncorner = gel->NCornerNodes();

        if(fCmesh->ApproxSpace().Style() != TPZCreateApproximationSpace::EMultiphysics) nConnects = ncorner; //Ask

        for (int64_t iconn = 0; iconn < nConnects; iconn++) {
            
            int64_t seq = cel->Connect(iconn).SequenceNumber();
            
            auto firstEq = fCmesh->Block().Position(seq);
            
            int64_t blockSize = fCmesh->Block().Size(seq);

            REAL bcValue;
            bool found = false;
            for (auto& bc : fInputFile["BCs"]){
                if(bc["matId"] == elMatID){
                    bcValue = bc["Value2"][0];
                    bcType = bc["Type"];
                    found = true;
                    break;
                }
            }

            if(!found) DebugStop();

            if(bcType == condType){
                for (int64_t eq = firstEq; eq < firstEq + blockSize; eq++) { // loop over equations block
                    if (eq - firstEq < ncorner) cmesh_sol.PutVal(eq, 0, 0.0);
                }
            }
        }
    }

    if(fCmesh->ApproxSpace().Style() == TPZCreateApproximationSpace::EMultiphysics) fCmesh->TransferMultiphysicsSolution(); 

    // When the internal dofs are condensed, the analysis solution size is different from the cmesh solution size
    // Analysis only holds the independent equations, while cmesh holds all equations
    // Insert cmesh Solution to the Analysis Solution
    int cmesh_neq = fCmesh->NEquations();
    TPZFMatrix<STATE> &sol = fAnalysis->Solution();
    for (int i = 0; i < cmesh_neq; i++)
    {
        sol.PutVal(i, 0, cmesh_sol.GetVal(i, 0));
    }
}

void DynamicSimulation::ApplyEquationFilter(int condType){

    fCmesh->LoadReferences();
    std::set<int64_t> removeEquations;
    TPZFMatrix<STATE> sol = fCmesh->Solution();

    int bcId = 0;
    int bcType = 0;

    for (auto el : fGmesh->ElementVec())
    {
        int elMatID = el->MaterialId();

        if (fStoreMatIds.find(elMatID) == fStoreMatIds.end())
            continue;

        for(auto& bc : fInputFile["BCs"]){
            bcId = bc["matId"];
            bcType = bc["Type"];
            if(bcId == elMatID) 
                break;
        }

        if (bcType != condType)
            continue;

        TPZCompEl *compEl = el->Reference();

        int64_t nConnects = compEl->NConnects();

        for (int64_t iconn = 0; iconn < nConnects; iconn++)
        {
            int64_t seq = compEl->Connect(iconn).SequenceNumber();
            auto firstEq = fCmesh->Block().Position(seq);
            int64_t blockSize = fCmesh->Block().Size(seq);

            for (int64_t eq = firstEq; eq < firstEq + blockSize; eq++)
            {
                removeEquations.insert(eq);
            }
        }
    }

    TPZEquationFilter filter(fCmesh->NEquations());
    filter.ExcludeEquations(removeEquations);
    fAnalysis->StructMatrix()->EquationFilter() = filter;
}
