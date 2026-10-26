#include "sources.h"
#include "TPZNullMaterial.h"
#include "TPZLagrangeMultiplierCS.h"

TPZGeoMesh* GenerateGeoMesh(std::string filename, json inputFile, std::set<int> &matIDvolEls, std::set<int> &matIDBCs, std::string meshName) {
    
    TPZGmshReader GeometryFine;
    TPZGeoMesh *gmesh;
    REAL l = 1.0;
    GeometryFine.SetCharacteristiclength(l);


    TPZManVector<std::map<std::string,int>,4> dim_name_and_physical_tag(4);

    int dim = inputFile["Dimension"];

    for(auto& domain : inputFile["DomainData"]){
        if(domain.find("Name") == domain.end()) DebugStop(); // check if the information exists
        dim_name_and_physical_tag[dim][domain["Name"]] = domain["matId"];
        int layId = domain["matId"];
        matIDvolEls.insert(layId);
    }

    for(auto& fault : inputFile["FaultData"]){
        if(fault.find("Name") == fault.end()) DebugStop();
        dim_name_and_physical_tag[dim-1][fault["Name"]] = fault["matId"];
    }

    for(auto& bc : inputFile["BCs"]){
        if(bc.find("Name") == bc.end()) DebugStop(); 
        dim_name_and_physical_tag[bc["Dim"]][bc["Name"]] = bc["matId"];
        int bcId = bc["matId"];
        matIDBCs.insert(bcId);
    }

    GeometryFine.SetDimNamePhysical(dim_name_and_physical_tag);
    gmesh = GeometryFine.GeometricGmshMesh(filename,nullptr,false);
    gmesh->SetName(meshName);

    return gmesh;
}

TPZGeoMesh* ExtrudeMesh(TPZGeoMesh* finegmesh, REAL thickness, int numLayers, std::set<int> &matIdBCs, std::string meshName){

    TPZExtendGridDimension extedGrid(finegmesh, thickness);

    int lastId = *matIdBCs.rbegin();

    TPZGeoMesh* gmesh = extedGrid.ExtendedMesh(numLayers, lastId+1, lastId+2);

    gmesh->SetName(meshName);

    return gmesh;
}

TPZCompMesh *CreateCompMesh(TPZGeoMesh* gmesh, json inputFile, int HybridType, std::set<int> &matIDpostProcess){

    int fHybridType = inputFile["Simulation"]["ApproximationType"];
    int Dim = inputFile["Dimension"];
    int pOrder = inputFile["Simulation"]["pOrder"];
    int internalOrder = inputFile["Simulation"]["internalOrder"];
    int fNSteps = inputFile["Simulation"]["Steps"];
    int onlyPostProcFault = inputFile["Simulation"]["PostProcFault"];


    int nLayers = inputFile["nLayers"];
    std::set<int> layerIds;
    std::set<int> faultIds;
    std::map<int,REAL> Elas; // matId --> Elas
    std::map<int,REAL> nu; // matId --> nu
    std::map<int,REAL> rho; // matId --> rho
    std::map<int,REAL> cohesion; // matId --> cohesion
    std::map<int,REAL> friction; // matId --> friction angle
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

    for(auto& layer : inputFile["DomainData"]){
        if(layer.find("Name") == layer.end()) DebugStop(); // check if the information exists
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

    for(auto& fault : inputFile["FaultData"]){
        if(fault.find("Name") == fault.end()) DebugStop(); // check if the information exists
        int faultId = fault["matId"];
        faultIds.insert(faultId);
        cohesion[fault["matId"]] = fault["Cohesion"];
        friction[fault["matId"]] = fault["Friction"];
        preStressVec[0] = fault["PreStress"][0];
        preStressVec[1] = fault["PreStress"][1];
        preStressVec[2] = fault["PreStress"][2];
        preStress[fault["matId"]] = preStressVec;
    }

    for(auto& bc : inputFile["BCs"]){
        if(bc.find("Name") == bc.end()) DebugStop();
        int bcId = bc["matId"];
        bcIds.insert(bcId);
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
    TPZH1ApproxCreator approxCreator(gmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(HybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard); // EStandard, EStandardSquared, ESemi
        approxCreator.SetHybridizeBoundary(); 
        approxCreator.SetShouldCondense(true); 
    }
    else {
        approxCreator.SetHybridType(HybridizationType::ENone);
        approxCreator.SetShouldCondense(false);
    }
    approxCreator.IsRigidBodySpaces() = true;
    approxCreator.SetDefaultOrder(pOrder);
    approxCreator.SetExtraInternalOrder(internalOrder);


    // In-Situ State Stress / Body Forces
    TPZVec<STATE> fForces(3, 0.0);
    STATE pp = inputFile["InSitu_Stress"]["Pore-Pressure"];
    STATE fxf = inputFile["InSitu_Stress"]["Sigma_H"]; 
    STATE fyf = inputFile["InSitu_Stress"]["Sigma_v"];
    STATE fzf = inputFile["InSitu_Stress"]["Sigma_h"]; 
    fForces[0] = fxf;
    fForces[1] = fyf;
    fForces[2] = fzf;


    int planestrain = 0; 
    int planestress = 1;


    // Add materials
    TPZElasticity2D *matLayer = nullptr;
    // TPZHybridElasticity2D *matLayer = nullptr;
    // if(fHybridType) matLayer = dynamic_cast<TPZHybridElasticity2D*>(matLayer);

    for(int layId : layerIds){
        if(HybridType) {
            // if (layId == 121 || layId == 122) pp = 0.0; //! toto Apagar isso
            // else pp = inputFile["InSitu_Stress"]["Pore-Pressure"];
            // fyf = rho[layId]*9.81/1.0e6; //! toto Apagar isso
            // REAL Ko = 1.0;
            // if (layId == 111 || layId == 112 || layId == 121 || layId == 122 || layId == 131 || layId == 132) Ko = 0.72; //! toto Apagar isso
            // else if (layId == 141 || layId == 142 || layId == 151 || layId == 152 || layId == 161 || layId == 162) Ko = 0.9; //! toto Apagar isso
            // fxf = fyf*Ko; //! toto Apagar isso
            if (Dim == 2) matLayer = new TPZHybridElasticity2D(layId, Elas[layId], nu[layId], fxf, fyf, pp, planestress);
            //else if (Dim == 3) matLayer = new TPZHybridElasticity3D(layId, Elas[layId], nu[layId], fForces);
        }
        else {
            if (Dim == 2) matLayer = new TPZElasticity2D(layId, Elas[layId], nu[layId], fxf, fyf, pp, planestress);
            //else if (Dim == 3) matLayer = new TPZElasticity3D(layId, Elas[layId], nu[layId], fForces);
        }
        matLayer->SetPreStress(preStress[layId][0], preStress[layId][1], preStress[layId][2], 0.0);
        //matLayer->SetForcingFunction(inSituStress,1);
        approxCreator.InsertMaterialObject(matLayer);
    }

    // Add boundary conditions
    // TPZFMatrix<REAL> val1(2, 2, 0.0);
    // TPZVec<STATE> val2(2,0.0);

    for(int bcId : bcIds){
        TPZFMatrix<STATE> val1(2, 2, 0.0);
        TPZVec<STATE> val2(2, 0.0);

        auto it1 = bcValues1.find(bcId);
        if (it1 != bcValues1.end()) val1 = it1->second;

        auto it2 = bcValues2.find(bcId);
        if (it2 != bcValues2.end()) val2 = it2->second;

        TPZBndCondT<STATE> *bcDomain = matLayer->CreateBC(matLayer, bcId, bcTypes[bcId], val1, val2);
        if(bcForcingFuncs[bcId]) {
            bcDomain->SetForcingFunctionBC(inSituStressBC(bcId),1);
            matLayer->SetLoadFunctionBC(); // For applied load
        }
        approxCreator.InsertMaterialObject(bcDomain, bcHyb[bcId]);
    }

    TPZCompMesh *cmesh;
    std::string CompMeshName;
    if(HybridType){
        cmesh = approxCreator.CreateApproximationSpace();
        CompMeshName = "CompMesh_Hyb";
    }
    else{ 
        cmesh = approxCreator.CreateClassicH1ApproximationSpace();
        CompMeshName = "CompMesh_H1";
    }
    cmesh->SetName(CompMeshName);

    int LagMatId = approxCreator.HybridData().fLagrangeMatId; 
    int dim = cmesh->Dimension() - 1;
    int nstate = Dim;

    // if(!onlyPostProcFault && cmesh->FindMaterial(LagMatId)){
    //     cmesh->DeleteMaterial(LagMatId);
    //     auto nullmat = new TPZNullMaterialSol(LagMatId, dim, nstate);
    //     nullmat->SetPorePressure(pp, 0.0);
    //     cmesh->InsertMaterialObject(nullmat);
    //     matIDpostProcess.insert(LagMatId);
    // }


    if (auto* cmesh_mult = dynamic_cast<TPZMultiphysicsCompMesh*>(cmesh)) {
        auto& meshvec = cmesh_mult->MeshVector();
        TPZCompMesh* flux_mesh = meshvec[0];
        for(int faultId : faultIds){
            TPZNullMaterial<STATE> *matFrac0 = new TPZNullMaterial<STATE>(faultId, 1, 2);
            TPZNullMaterial<STATE> *matSlip0 = new TPZNullMaterial<STATE>(faultId+10, 1, 2);
            TPZNullMaterialSol *matFrac = new TPZNullMaterialSol(faultId, 1, 2);
            TPZSlipMaterial *matSlip = new TPZSlipMaterial(faultId+10, 1, 2); //! Change this method
            matFrac->SetPorePressure(pp, preStress[faultId][0]);
            matFrac->SetCriterionParameters(cohesion[faultId], friction[faultId]); //! CParameters HardCoded
            matSlip->SetPorePressure(pp, preStress[faultId][0]);
            matSlip->SetCriterionParameters(cohesion[faultId], friction[faultId]);
            flux_mesh->InsertMaterialObject(matFrac0);
            flux_mesh->InsertMaterialObject(matSlip0);
            cmesh->InsertMaterialObject(matFrac);
            cmesh->InsertMaterialObject(matSlip); 
            matIDpostProcess.insert(faultId); 
        }

        for (int el = 0; el < gmesh->NElements(); el++){
        
            TPZGeoEl* gel = gmesh->Element(el);
        
            int elId = gel->MaterialId();
        
            if (elId != LagMatId) continue;
        
            int nsides = gel->NSides();
            int nnodes = gel->NCornerNodes();
        
            if (!onlyPostProcFault) {
                for(int faultId : faultIds){
                    gel->SetMaterialId(faultId);
                }
            }

            else {
                for(int side = nnodes; side < nsides; side++){
                    TPZGeoElSide gelside(gel, side);
                    for(int faultId : faultIds){
                        bool hasFaultNeigh = gelside.HasNeighbour(faultId); 
                        if (hasFaultNeigh) {
                            gel->SetMaterialId(faultId);
                            break;
                        }
                    }
                }
            }
        }
    }

    return cmesh;
}


TPZCompMesh *CreateCompMesh3D(TPZGeoMesh* gmesh, json inputFile, int HybridType, std::set<int> &matIDpostProcess){

    const int Dim = inputFile["Dimension"];
    if (!gmesh || Dim != 3 || gmesh->Dimension() != Dim) {
        DebugStop();
        return nullptr;
    }

    int pOrder = inputFile["Simulation"]["pOrder"];
    int internalOrder = inputFile["Simulation"]["internalOrder"];
    int onlyPostProcFault = inputFile["Simulation"]["PostProcFault"];


    std::set<int> layerIds;
    std::set<int> faultIds;
    std::map<int,REAL> Elas; // matId --> Elas
    std::map<int,REAL> nu; // matId --> nu
    std::map<int,REAL> cohesion; // matId --> cohesion
    std::map<int,REAL> friction; // matId --> friction angle
    std::map<int,TPZManVector<double, 3>> preStress; 
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs; // matId --> HasForcingFunc
    std::map<int,int> bcHyb; // matId --> ShouldHybridize
    std::map<int,int> bcTypes; // matId --> Type
    std::map<int,TPZManVector<double, 3>> bcNormal; // matId --> unit normal to the surface
    std::map<int,TPZFMatrix<REAL>> bcValues1; // matId --> Value1
    std::map<int,TPZManVector<STATE, 3>> bcValues2; // matId --> Value2
    TPZFMatrix<STATE> bcValueMat(Dim,Dim,0.0);
    TPZManVector<STATE, 3>  bcValueVec = {0.0, 0.0, 0.0};
    TPZManVector<STATE, 3>  bcNormalVec = {0.0, 0.0, 0.0};

    for(auto& layer : inputFile["DomainData"]){
        if(layer.find("Name") == layer.end()) DebugStop(); // check if the information exists
        int layId = layer["matId"];
        layerIds.insert(layId);
        Elas[layer["matId"]] = layer["Young"];
        nu[layer["matId"]] = layer["Poisson"];
        preStressVec[0] = layer["PreStress"][0];
        preStressVec[1] = layer["PreStress"][1];
        preStressVec[2] = layer["PreStress"][2];
        preStress[layer["matId"]] = preStressVec;
    }

    for(auto& fault : inputFile["FaultData"]){
        if(fault.find("Name") == fault.end()) DebugStop(); // check if the information exists
        int faultId = fault["matId"];
        faultIds.insert(faultId);
        cohesion[faultId] = fault["Cohesion"];
        friction[faultId] = fault["Friction"];
        preStressVec[0] = fault["PreStress"][0];
        preStressVec[1] = fault["PreStress"][1];
        preStressVec[2] = fault["PreStress"][2];
        preStress[fault["matId"]] = preStressVec;
    }

    for(auto& bc : inputFile["BCs"]){
        if(bc.find("Name") == bc.end()) DebugStop();
        int bcId = bc["matId"];
        bcIds.insert(bcId);
        bcForcingFuncs[bc["matId"]] = bc["ForcingFunction"];
        bcHyb[bc["matId"]] = bc["HybridizeBC"];
        bcTypes[bc["matId"]] = bc["Type"];
        bcValueVec[0] = bc["Value2"][0];
        bcValueVec[1] = bc["Value2"][1];
        bcValueVec[2] = bc["Value2"][2];
        bcValues2[bc["matId"]] = bcValueVec;
        if(bc.find("normal") != bc.end()){
            bcNormalVec[0] = bc["normal"][0];
            bcNormalVec[1] = bc["normal"][1];
            bcNormalVec[2] = bc["normal"][2];
            bcNormal[bc["matId"]] = bcNormalVec;
        }
        if (bc.find("Value1") != bc.end()) {
            for (int i = 0; i < Dim; i++) {
                for (int j = 0; j < Dim; j++) {
                    bcValueMat(i, j) = bc["Value1"][i][j];
                }
            }
            bcValues1[bc["matId"]] = bcValueMat;
        }
    }


    if (layerIds.empty()) {
        DebugStop();
        return nullptr;
    }

    // Create and Set-Up Approximation Spaces
    TPZH1ApproxCreator approxCreator(gmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(HybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard); // EStandard, EStandardSquared, ESemi
        approxCreator.SetHybridizeBoundary(); 
        approxCreator.SetShouldCondense(true); 
    }
    else {
        approxCreator.SetHybridType(HybridizationType::ENone);
        approxCreator.SetShouldCondense(false);
    }
    approxCreator.IsRigidBodySpaces() = true;
    approxCreator.SetDefaultOrder(pOrder);
    approxCreator.SetExtraInternalOrder(internalOrder);


    // In-Situ State Stress / Body Forces
    TPZVec<STATE> fForces(Dim, 0.0);
    STATE pp = inputFile["InSitu_Stress"]["Pore-Pressure"];
    STATE fxf = inputFile["InSitu_Stress"]["Sigma_H"]; //-2700*9.81e-6;
    STATE fyf = inputFile["InSitu_Stress"]["Sigma_v"];
    STATE fzf = inputFile["InSitu_Stress"]["Sigma_h"]; 
    fForces[0] = fxf;
    fForces[1] = fyf;
    fForces[2] = fzf;


    // Add materials
    TPZElasticity3D *matLayer = nullptr;

    for(int layId : layerIds){
        if(HybridType) {

            matLayer = new TPZHybridElasticity3D(layId, Elas[layId], nu[layId], fForces);
        }
        else {
            matLayer = new TPZElasticity3D(layId, Elas[layId], nu[layId], fForces);
        }
        matLayer->SetPreStress(preStress[layId][0], preStress[layId][1], 0.0, preStress[layId][2]);
        //matLayer->SetForcingFunction(inSituStress,1);
        approxCreator.InsertMaterialObject(matLayer);
    }

    // Add boundary conditions

    for(int bcId : bcIds){
        TPZFMatrix<STATE> val1(Dim, Dim, 0.0);
        TPZVec<STATE> val2(Dim, 0.0);

        auto it1 = bcValues1.find(bcId);
        if (it1 != bcValues1.end()) val1 = it1->second;

        auto it2 = bcValues2.find(bcId);
        if (it2 != bcValues2.end()) val2 = it2->second;

        TPZBndCondT<STATE> *bcDomain = matLayer->CreateBC(matLayer, bcId, bcTypes[bcId], val1, val2);
        if(bcForcingFuncs[bcId]) {
            bcDomain->SetForcingFunctionBC(inSituStressBC(bcId),1);
            matLayer->SetLoadFunctionBC(); // For applied load
        }
        approxCreator.InsertMaterialObject(bcDomain, bcHyb[bcId]);
    }

    TPZCompMesh *cmesh;
    std::string CompMeshName;
    if(HybridType){
        cmesh = approxCreator.CreateApproximationSpace();
        CompMeshName = "CompMesh_Hyb";
    }
    else{ 
        cmesh = approxCreator.CreateClassicH1ApproximationSpace();
        CompMeshName = "CompMesh_H1";
    }
    cmesh->SetName(CompMeshName);

    int LagMatId = approxCreator.HybridData().fLagrangeMatId; 
    int DimLM = cmesh->Dimension() - 1;
    int nstate = Dim;

    if(!onlyPostProcFault && cmesh->FindMaterial(LagMatId)){
        cmesh->DeleteMaterial(LagMatId);
        auto nullmat = new TPZNullMaterialSol(LagMatId, DimLM, nstate);
        nullmat->SetPorePressure(pp, 0.0);
        cmesh->InsertMaterialObject(nullmat);
        matIDpostProcess.insert(LagMatId);
    }


    if (auto* cmesh_mult = dynamic_cast<TPZMultiphysicsCompMesh*>(cmesh)) {
        auto& meshvec = cmesh_mult->MeshVector();
        TPZCompMesh* flux_mesh = meshvec[0];
        for(int faultId : faultIds){
            TPZNullMaterial<STATE> *matFrac0 = new TPZNullMaterial<STATE>(faultId, DimLM, nstate);
            TPZNullMaterial<STATE> *matSlip0 = new TPZNullMaterial<STATE>(faultId+10, DimLM, nstate);
            TPZNullMaterialSol *matFrac = new TPZNullMaterialSol(faultId, DimLM, nstate);
            TPZSlipMaterial *matSlip = new TPZSlipMaterial(faultId+10, DimLM, nstate);
            matFrac->SetPorePressure(pp, preStress[faultId][0]);
            matFrac->SetCriterionParameters(cohesion[faultId], friction[faultId]); // Same criterion as CreateCompMesh.
            matSlip->SetPorePressure(pp, preStress[faultId][0]);
            matSlip->SetCriterionParameters(cohesion[faultId], friction[faultId]);
            flux_mesh->InsertMaterialObject(matFrac0);
            flux_mesh->InsertMaterialObject(matSlip0);
            cmesh->InsertMaterialObject(matFrac);
            cmesh->InsertMaterialObject(matSlip);
        }

        for (int el = 0; el < gmesh->NElements(); el++){
        
            TPZGeoEl* gel = gmesh->Element(el);
        
            if (!gel || gel->HasSubElement() || gel->Dimension() != DimLM) continue;

            int elId = gel->MaterialId();
        
            if (elId != LagMatId) continue;
        
            int nsides = gel->NSides();
            // Only match the whole 2D face; an edge neighbour alone does not
            // identify a fault surface in a 3D mesh.
            for(int side = 0; side < nsides; side++){
                if (gel->SideDimension(side) != DimLM) continue;
                TPZGeoElSide gelside(gel, side);
                for(int faultId : faultIds){
                    bool hasFaultNeigh = gelside.HasNeighbour(faultId); 
                    if (hasFaultNeigh) {
                        gel->SetMaterialId(faultId);
                        if(onlyPostProcFault) matIDpostProcess.insert(faultId);
                        break;
                    }
                }
            }
        }
    }

    return cmesh;
}


void ApplyPreStress(TPZCompMesh* cmesh, json inputFile, int step){

    int fNSteps = inputFile["Simulation"]["Steps"];
    int Dim = inputFile["Dimension"];
    std::set<int> layerIds;
    std::map<int,TPZManVector<double, 3>> preStress; 
    std::map<int,TPZManVector<double, 3>> stepStress; 
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};
    TPZManVector<double, 3>  stepStressVec = {0.0, 0.0, 0.0};

    for(auto& layer : inputFile["DomainData"]){
        if(layer.find("StepStress") == layer.end()) DebugStop(); 
        int layId = layer["matId"];
        layerIds.insert(layId);
        for (int i = 0; i < 3; i++) {
            STATE stepStress = layer["StepStress"][i].get<STATE>(); //! stepStress o valor que será adicionado
            STATE preStress = layer["PreStress"][i].get<STATE>(); //! stepStress o valor que será adicionado
        
            preStressVec[i] = preStress + (stepStress) * step / fNSteps;
        }
        preStress[layId] = preStressVec;
    }

    for(int layId : layerIds){
        TPZMaterial* layMat = cmesh->FindMaterial(layId);
        if(!layMat) DebugStop();
        if (Dim == 2) {
            TPZHybridElasticity2D* elasMat = dynamic_cast<TPZHybridElasticity2D*>(layMat);
            elasMat->SetPreStress(preStress[layId][0], preStress[layId][1], preStress[layId][2], 0.0);
        }
        else if (Dim == 3) {
            TPZHybridElasticity3D* elasMat = dynamic_cast<TPZHybridElasticity3D*>(layMat);
            elasMat->SetPreStress(preStress[layId][0], preStress[layId][1], 0.0, preStress[layId][2]);
        }
    }

    if (auto* cmesh_mult = dynamic_cast<TPZMultiphysicsCompMesh*>(cmesh)) {
        auto& meshvec = cmesh_mult->MeshVector();
        TPZCompMesh* flux_mesh = meshvec[0];
        for(auto& fault : inputFile["FaultData"]){
            int faultId = fault["matId"];
            for (int i = 0; i < 3; i++) {
                STATE stepStress = fault["StepStress"][i].get<STATE>(); //! stepStress o valor que será adicionado
                STATE preStress = fault["PreStress"][i].get<STATE>(); //! stepStress o valor que será adicionado
        
                preStressVec[i] = preStress + (stepStress) * step / fNSteps;
            }
            preStress[faultId] = preStressVec;

            TPZMaterial* faultMat = cmesh->FindMaterial(faultId);
            if(!faultMat) DebugStop();
            TPZNullMaterialSol *matFrac = dynamic_cast<TPZNullMaterialSol*>(faultMat);
            matFrac->SetPorePressure(0.0, preStress[faultId][0]); 
        }
    }
}

void ApplyFaultCohesion(TPZCompMesh* cmesh, json inputFile, std::set<int> &matIDpostProcess, int step){

    int fNSteps = inputFile["Simulation"]["Steps"];
    int Dim = inputFile["Dimension"];
    std::set<int> faultIds;
    TPZManVector<STATE, 3> cohesionFault(3, 0.0);

    for(auto& fault : inputFile["FaultData"]){
        if(fault.find("Stiff") == fault.end()) DebugStop(); 
        int faultId = fault["matId"];
        faultIds.insert(faultId);
        for (int d = 0; d < Dim; d++) cohesionFault[d] = fault["Stiff"][d];
    }

    for(int faultId : faultIds){
        TPZMaterial* faultMat = cmesh->FindMaterial(faultId+10);
        if(!faultMat) DebugStop();

        TPZSlipMaterial *matFrac = dynamic_cast<TPZSlipMaterial*>(faultMat);
        matFrac->SetFaultStiff(cohesionFault);
    }

    TPZGeoMesh* gmesh = cmesh->Reference();

    for (int el = 0; el < gmesh->NElements(); el++){
        
        TPZGeoEl* gel = gmesh->Element(el);
        
        int elId = gel->MaterialId();
        
        if (faultIds.find(elId) == faultIds.end()) continue;

        int slipTendency = 1; //FailureCheck(gel); //! Chgange this!!!
        if (slipTendency) {
            gel->SetMaterialId(elId+10); //! Change this method
        }
        matIDpostProcess.insert(elId+10); //! Post proc faltId+10 
    }
}


void LinePlot(TPZGeoMesh *gmesh, TPZCompMesh* cmesh, std::set<int> lineMatId, std::set<int> &matIDvolEls, std::map<REAL, TPZVec<REAL>> &results) {

    cmesh->LoadReferences();
    results.clear();

    for (int64_t el = 0; el < gmesh->NElements(); el++) {
        
        int faultLine = 1;
        TPZGeoEl* gel = gmesh->Element(el);
        int matId = gel->MaterialId();

        if (lineMatId.find(matId) == lineMatId.end()) continue;

        TPZCompEl* cel = gel->Reference();
        int iside = gel->NSides() - 1;
        TPZGeoElSide gelside(gel, iside);

        TPZGeoElSide neighSide = gelside.Neighbour();
        TPZGeoEl* neighEl = neighSide.Element();

        TPZManVector<REAL, 3> xCenter(3), xiCenter(2), xCenter2(3);
        TPZManVector<REAL, 3> pt(1), xi(2), xreal(3, 0.0);

        while(neighSide != gelside)
        {
	    	if (neighSide.Element()->Dimension() == 2 && !faultLine){
                neighEl = neighSide.Element();
                gelside.CenterX(xCenter);
                TPZGeoElSide faceSide(neighEl, neighEl->NSides()-1);
                faceSide.CenterX(xCenter2);
                REAL dx = xCenter2[0] - xCenter[0];
                if (dx < 0) { // getting elements to the left
                    break;
                }
            }
            else if (faultLine) {
                neighEl = neighSide.Element();
                if (lineMatId.find(neighEl->MaterialId()) != lineMatId.end()) {
                    cel = neighEl->Reference();
                    break;
                }
            }
            neighSide = neighSide.Neighbour();
        }

	    TPZIntPoints *integ = gel->CreateSideIntegrationRule(gel->NSides()-1,4); // Make loop over integration points
        int npoints = integ->NPoints();

        TPZVec<STATE> postProc(2, 0.0);
        TPZVec<STATE> sigV(1, 0.0);
        TPZVec<STATE> displacement(3, 0.0);
        TPZVec<STATE> sigH(1, 0.0);
        TPZVec<STATE> pp(1, 0.0);
        TPZVec<STATE> sigTsigN(1, 0.0);


        for (int point = 0; point < npoints; point++) {
            REAL weight;
            integ->Point(point, pt, weight);
            

            if(!faultLine){
                // Transformation between the master elem space of one side of an element 
                // to the master elem space of a neighbour side
                TPZTransform<> transf1 = gelside.NeighbourSideTransform(neighSide);
                TPZTransform<> transf2 = neighEl->SideToSideTransform(neighSide.Side(),neighEl->NSides()-1);
                TPZTransform<> transf = transf2.Multiply(transf1); 
		        transf.Apply(pt, xi);

                cel = neighEl->Reference();
                if (!cel)
                    continue;
                cel->Solution(xi, 30, sigH); // sigV -> 6, sigH -> 5 
                cel->Solution(xi, 31, sigV); // sigV -> 6, sigH -> 5 
                cel->Solution(xi, 32, pp); // sigV -> 6, sigH -> 5 
                cel->Solution(xi, 9, displacement); 
                postProc[1] = displacement[1];
                postProc[0] = displacement[0];
                neighEl->X(xi, xreal);
            }
            else{
                // xi.Resize(gel->Dimension());
                // gel->CenterPoint(gel->NNodes(),xi);
                if (!cel)
                    continue;
                cel->Solution(pt, 6, sigTsigN);
                cel->Solution(pt, 5, pp); 
                postProc[1] = sigTsigN[0];
                postProc[0] = pp[0];
                gel->X(pt, xreal);
            }

            results.insert({xreal[1], postProc});
        }
    }
}


void FailureSearch(TPZGeoMesh *gmesh, TPZCompMesh* cmesh, std::set<int> lineMatId, std::set<int> &matIDvolEls, std::map<REAL, TPZVec<REAL>> &results) {

    cmesh->LoadReferences();
    results.clear();

    for (int64_t el = 0; el < gmesh->NElements(); el++) {
        
        TPZGeoEl* gel = gmesh->Element(el);
        int matId = gel->MaterialId();

        if (lineMatId.find(matId) == lineMatId.end()) continue;

        int iside = gel->NSides() - 1;
        TPZGeoElSide gelside(gel, iside);

        TPZGeoElSide neighSide = gelside.Neighbour();
        TPZGeoElSide neighSide2 = gelside.Neighbour();
        TPZGeoEl* neighEl = neighSide.Element();
        TPZGeoEl* neighEl2 = neighSide2.Element();
        TPZCompEl* cel = neighEl->Reference();
        TPZCompEl* cel2 = neighEl2->Reference();

        TPZManVector<REAL, 3> xCenter(3), xiCenter(2), xCenter2(3);
        TPZManVector<REAL, 3> pt(1), xi(2), xreal(3, 0.0);

        // searching for fault elements 
        while(neighSide != gelside)
        {
            neighEl = neighSide.Element();
            if (lineMatId.find(neighEl->MaterialId()) != lineMatId.end()) {
                cel = neighEl->Reference();
                break;
            }

            neighSide = neighSide.Neighbour();
        }

        // searching for 2d neighbours of the fault
        while(neighSide2 != gelside)
        {
            neighEl2 = neighSide2.Element();
            gelside.CenterX(xCenter);
            TPZGeoElSide faceSide(neighEl2, neighEl2->NSides()-1);
            faceSide.CenterX(xCenter2);
            REAL dx = xCenter2[0] - xCenter[0];
            if (dx < 0) { // getting elements to the left
                cel2 = neighEl2->Reference();
                break;
            }

            neighSide2 = neighSide2.Neighbour();
        }

	    TPZIntPoints *integ = gel->CreateSideIntegrationRule(gel->NSides()-1,4); // Make loop over integration points
        int npoints = integ->NPoints();

        TPZVec<STATE> postProc(2, 0.0);
        TPZVec<STATE> slipTendency(1, 0.0);
        TPZVec<STATE> pp(1, 0.0);


        for (int point = 0; point < npoints; point++) {
            REAL weight;
            integ->Point(point, pt, weight);

            if (!cel)
                continue;
            cel->Solution(pt, 5, pp);
            cel->Solution(pt, 6, slipTendency);
            postProc[0] = pp[0];
            postProc[1] = slipTendency[0];
            gel->X(pt, xreal);

            if (slipTendency[0] > 1)
                results.insert({xreal[1], postProc});
        }
    }
}

int FailureCheck(TPZGeoEl* gel) {

    int result = 0;
    double aux = 0.0;
    int matId = gel->MaterialId(); //! Assuming it is already a fault element
    int iside = gel->NSides() - 1;
    TPZGeoElSide gelside(gel, iside);
    TPZGeoElSide neighSide = gelside.Neighbour();
    TPZGeoEl* neighEl = neighSide.Element();
    TPZCompEl* cel = gel->Reference();

    TPZManVector<REAL, 3> xCenter(3), xiCenter(2), xCenter2(3);
    TPZManVector<REAL, 3> pt(1), xi(2), xreal(3, 0.0);

    //searching for fault elements 
    // while(neighSide != gelside)
    // {
    //     neighEl = neighSide.Element();
    //     if (neighEl->MaterialId() == matId) {
    //         cel = neighEl->Reference();
    //         break;
    //     }
    //     neighSide = neighSide.Neighbour();
    // }
	TPZIntPoints *integ = gel->CreateSideIntegrationRule(gel->NSides()-1,4); // Make loop over integration points
    int npoints = integ->NPoints();
    TPZVec<STATE> postProc(2, 0.0);
    TPZVec<STATE> slipTendency(1, 0.0);
    TPZVec<STATE> pp(1, 0.0);
    for (int point = 0; point < npoints; point++) {
        REAL weight;
        integ->Point(point, pt, weight);
        if (!cel)
            continue;
        cel->Solution(pt, 5, pp);
        cel->Solution(pt, 6, slipTendency);
        postProc[0] = pp[0];
        postProc[1] = slipTendency[0];
        gel->X(pt, xreal);
        
        aux = slipTendency[0];
        if(slipTendency[0] > 1.0)
            result = 1;
        
    }

    return result;
}


void SetAnalysis(TPZLinearAnalysis* an, TPZCompMesh* cmesh){

    #ifdef PZ_USING_MKL
    TPZSSpStructMatrix<STATE> matMixed(cmesh);
    #else
    TPZFStructMatrix<STATE> matMixed(cmesh);
    #endif
    matMixed.SetNumThreads(0);
    an->SetStructuralMatrix(matMixed);

    TPZStepSolver<STATE> step;
    step.SetDirect(ELU); // Cholesky?
    an->SetSolver(step);
    
    an->Assemble();
    an->Solve();
}


void gravityLoad(const TPZVec<REAL> &loc, TPZVec<REAL> &result){
    STATE grav = 9.81;
    STATE rho = 2.8e3; //! Ver pegar de cada layer
    result[0] = 0;
    result[1] = rho*grav*loc[1];
    result[2] = 0;
}

void inSituStress(const TPZVec<REAL> &loc, TPZVec<REAL> &result){
    std::ifstream filejson("/home/marina/programming/Biot-Research/Biot/Inputs/Ex5.json");

    json inputFile = json::parse(filejson,nullptr,true,true,true); 

    STATE sigV = inputFile["InSitu_Stress"]["Sigma_v"];
    STATE sigH = inputFile["InSitu_Stress"]["Sigma_H"];
    STATE sigh = inputFile["InSitu_Stress"]["Sigma_h"];
    STATE Pp = inputFile["InSitu_Stress"]["Pore-Pressure"];
    result[0] = sigh*loc[1]; 
    result[1] = sigV*loc[1];
    result[2] = 0;
}

void StressBCRight(const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){
    std::ifstream filejson("/home/marina/programming/Biot-Research/Biot/Inputs/Ex5.json");

    json inputFile = json::parse(filejson,nullptr,true,true,true); 

    //Achar uma função deslocamento cujo sigma seja linear

    rhsVal[0] = -0.50*2700*9.81e-6 * (loc[1]) - 2700*9.81e-6*50; //!Add poisson
    rhsVal[1] = 0;

    matVal(0,0) = 0; //du/dx //! Normal is zero because HybridizeBC!! ComputeNormal não computa sem vizinho
    matVal(0,1) = 0; //du/dy
    matVal(1,0) = 0; //dv/dx
    matVal(1,1) = loc[1]/5000; //dv/dy
}


void StressBCLeft(const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){
    rhsVal[0] = 0.50*2700*9.81e-6 * (loc[1]) + 2700*9.81e-6*50; //!Add poisson
    rhsVal[1] = 0;

    matVal(0,0) = 0; //du/dx //! Normal is zero because HybridizeBC!! ComputeNormal não computa sem vizinho
    matVal(0,1) = 0; //du/dy
    matVal(1,0) = 0; //dv/dx
    matVal(1,1) = loc[1]/5000; //dv/dy
}


std::function<void (const TPZVec<REAL> &, TPZVec<REAL> &, TPZFMatrix<REAL> &)> inSituStressBC(int bcId)
{
    switch (bcId) {
        case 4: return StressBCLeft;
        case 5: return StressBCRight;
        default: DebugStop();
    }
}


void PrintGeoMesh(TPZGeoMesh *gmesh){
    std::cout << "\nPrinting geo mesh in .txt and .vtk formats...\n";

    std::ofstream VTKGeoMeshFile(gmesh->Name() + ".vtk");
    std::ofstream TextGeoMeshFile(gmesh->Name() + ".txt");

    TPZVTKGeoMesh::PrintGMeshVTK(gmesh, VTKGeoMeshFile);
    gmesh->Print(TextGeoMeshFile);
}


void PrintCompMesh(TPZCompMesh *cmesh){
    std::cout << "\nPrinting comp mesh in .txt and .vtk formats...\n";

    std::ofstream VTKCompMeshFile(cmesh->Name() + ".vtk");
    std::ofstream TextCompMeshFile(cmesh->Name() + ".txt");

    TPZVTKGeoMesh::PrintCMeshVTK(cmesh, VTKCompMeshFile);
    cmesh->Print(TextCompMeshFile);
}


void PostProc(TPZCompMesh *cmesh, TPZManVector<std::string, 10> fields) {

}


TPZVec<REAL> ComputeError(TPZVec<TPZCompEl*> &celVecH1, TPZVec<TPZCompEl*> &celVecHyb, TPZFMatrix<STATE> &elSolMat){

    REAL error = 0;
    REAL elerror = 0;
    REAL energyH1 = 0;
    REAL energyHyb = 0;
    TPZVec<STATE> errorVec(1, 0.0);
    TPZVec<STATE> energyVec(2, 0.0);
    TPZVec<STATE> elenergyVec(2, 0.0);

    int nelsH1 = celVecH1.size();
    int nelsHyb = celVecHyb.size();

    for(int el = 0; el < nelsH1; el++){

        if(!celVecH1[el] || !celVecHyb[el]) continue;

        int64_t H1index = celVecH1[el]->Index();

        //errorVec = CalcElementError(celVecH1[el], celVecHyb[el]);
        elSolMat(H1index,0) = std::sqrt(errorVec[0]);
        error += errorVec[0];

        elenergyVec = CalcElementEnergy(celVecHyb[el]);
        energyH1 += elenergyVec[0];
        energyHyb += elenergyVec[1];
    }

    //errorVec[0] = std::sqrt(error);
    energyVec[0] = (1./2.)*energyH1;
    energyVec[1] = (1./2.)*energyHyb;

    //return errorVec;
    return energyVec;
}

TPZVec<STATE> CalcElementError(TPZCompEl* celH1, TPZCompEl* celHyb){

    REAL error = 0.;
    TPZVec<REAL> errorVec(1, 0.0);
    if(!celH1 || !celHyb) {
        std::cout << "No computational element found!\n";
        return errorVec;
    }

    int dim = celH1->Dimension();
    int matId = celH1->Reference()->MaterialId();

    TPZMaterial *matH1 = celH1->Material();
    TPZMaterial *matHyb = celHyb->Material();

    TPZElasticity2D *matElas = dynamic_cast<TPZElasticity2D*>(matH1); 
    TPZElasticity2D *matElasHyb = dynamic_cast<TPZElasticity2D*>(matHyb); 
    //downcasting—converting a base class pointer to a derived class pointer

    //const TPZIntPoints intrule = celH1->GetIntegrationRule(); 
    TPZGeoEl *gel = celH1->Reference();
    TPZIntPoints *intrule = gel->CreateSideIntegrationRule(gel->NSides()-1,4); //! WHAT ORDER
    int npoints = intrule->NPoints();

    TPZVec<REAL> xi(dim, 0.0);
    TPZFNMatrix<9,REAL> jac(dim,dim),jacinv(dim,dim),axes(dim,3); //jacobian
    REAL detjac;

    TPZVec<STATE> stressH1(3, 0.0);
    TPZVec<STATE> strainH1(3, 0.0);
    TPZVec<STATE> stressHyb(3, 0.0);
    TPZVec<STATE> strainHyb(3, 0.0);
    TPZFNMatrix<9,REAL> D(3, 3, 0.0);
    TPZFNMatrix<9,REAL> InvD(3, 3, 0.0); 
    REAL detD = 0;

    // Performing numerical integration
    for (int point = 0; point < npoints; point++) {
        REAL weight;
        intrule->Point(point, xi, weight);
        gel->Jacobian(xi, jac, axes, detjac, jacinv);

        celH1->Solution(xi, 10, stressH1); 
        celH1->Solution(xi, 11, strainH1); 
        celHyb->Solution(xi, 10, stressHyb);
        celHyb->Solution(xi, 11, strainHyb);

        matElas->ComputeD(xi, D); //! DID SOMETHING ILEGAL
        D.DeterminantInverse(detD, InvD);

        TPZFMatrix<STATE> fluxH1(3, 1, 0.0);
        TPZManVector<STATE,3> PreStress = matElas->GetPreStress();
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                fluxH1(i,0) += D(i,j)*strainH1[j];
            }
            fluxH1(i,0) += PreStress[i];
        }

        //? strain D strain 
        // for (int i = 0; i < 3; i++) { 
        //     for (int j = 0; j < 3; j++) {
        //         error += (strainH1[i]-strainHyb[i])*D(i,j)*(strainH1[j]-strainHyb[j]);
        //     }
        // }

        //? stress D^-1 stress 
        // for (int i = 0; i < 3; i++) { 
        //     for (int j = 0; j < 3; j++) {
        //         error += (stressH1[i]-stressHyb[i])*InvD(i,j)*(stressH1[j]-stressHyb[j]);
        //     }
        // }

        //? (stressHyb - D strainH1) D^-1 (stressHyb - D strainH1)
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                error += (fluxH1(i,0)-stressHyb[i])*InvD(i,j)*(fluxH1(j,0)-stressHyb[j]);
            }
        }

        errorVec[0] += error*weight*fabs(detjac);
    }
    delete intrule;
    return errorVec;
}

// TPZVec<REAL> CalcElementEnergy(TPZCompEl* celH1, TPZCompEl* celHyb){

//     REAL energyH1 = 0.;
//     REAL energyHyb = 0.;
//     TPZVec<REAL> energyVec(2, 0.0);
//     if(!celH1 || !celHyb) {
//         std::cout << "No computational element found!\n";
//         return energyVec;
//     }

//     int dim = celH1->Dimension();
//     int matId = celH1->Reference()->MaterialId();

 
//     TPZMaterial *matH1 = celH1->Material();
//     TPZMaterial *matHyb = celHyb->Material();

//     TPZElasticity2D *matElas = dynamic_cast<TPZElasticity2D*>(matH1); 
//     TPZHybridElasticity2D *matElasHyb = dynamic_cast<TPZHybridElasticity2D*>(matHyb); 
//     //downcasting—converting a base class pointer to a derived class pointer

//     //const TPZIntPoints intrule = celH1->GetIntegrationRule(); //! Ask
//     TPZGeoEl *gel = celH1->Reference();
//     TPZIntPoints *intrule = gel->CreateSideIntegrationRule(gel->NSides()-1,4); //! WHAT ORDER
//     int npoints = intrule->NPoints();

//     TPZVec<REAL> xi(dim, 0.0);
//     TPZFNMatrix<9,REAL> jac(dim,dim),jacinv(dim,dim),axes(dim,3); //jacobian
//     REAL detjac;

//     TPZVec<STATE> stressH1(3, 0.0);
//     TPZVec<STATE> strainH1(3, 0.0);
//     TPZVec<STATE> stressHyb(3, 0.0);
//     TPZVec<STATE> strainHyb(3, 0.0);
//     TPZFNMatrix<9, STATE> D(3, 3, 0.0); 

//     // Performing numerical integration
//     for (int point = 0; point < npoints; point++) {
//         REAL weight;
//         intrule->Point(point, xi, weight);
//         gel->Jacobian(xi, jac, axes, detjac, jacinv);

//         celH1->Solution(xi, 10, stressH1); 
//         celH1->Solution(xi, 11, strainH1); 
//         celHyb->Solution(xi, 10, stressHyb);
//         celHyb->Solution(xi, 11, strainHyb);

//         matElas->ComputeD(xi, D); //! DID SOMETHING ILEGAL

//         //? strain stress
//         for (int i = 0; i < dim; i++) { 
//             for (int j = 0; j < dim; j++) {
//                 energyH1 += (strainH1[i])*(stressH1[j]);
//             }
//         }

//         for (int i = 0; i < dim; i++) {
//             for (int j = 0; j < dim; j++) {
//                 energyHyb += strainHyb[i]*stressHyb[j];
//             }
//         }

//         //? strain D strain 
//         // for (int i = 0; i < 3; i++) { 
//         //     for (int j = 0; j < 3; j++) {
//         //         energyH1 += (strainH1[i])*D(i,j)*(strainH1[j]);
//         //     }
//         // }

//         // for (int i = 0; i < dim; i++) {
//         //     for (int j = 0; j < dim; j++) {
//         //         energyHyb += strainHyb[i]*D(i,j)*strainHyb[j];
//         //     }
//         // }

//         energyVec[0] += energyH1*weight*fabs(detjac);
//         energyVec[1] += energyHyb*weight*fabs(detjac);
//     }
//     delete intrule;
//     return energyVec;
// }

TPZVec<REAL> CalcElementEnergy(TPZCompEl* celHyb){

    REAL energyHyb = 0.;
    TPZVec<REAL> energyVec(2, 0.0);
    if(!celHyb) {
        std::cout << "No computational element found!\n";
        return energyVec;
    }

    int dim = celHyb->Dimension();
    int matId = celHyb->Reference()->MaterialId();

 
    TPZMaterial *matHyb = celHyb->Material();

    TPZHybridElasticity2D *matElasHyb = dynamic_cast<TPZHybridElasticity2D*>(matHyb); 
    //downcasting—converting a base class pointer to a derived class pointer

    //const TPZIntPoints intrule = celH1->GetIntegrationRule(); //! Ask
    TPZGeoEl *gel = celHyb->Reference();
    TPZIntPoints *intrule = gel->CreateSideIntegrationRule(gel->NSides()-1,4); //! WHAT ORDER
    int npoints = intrule->NPoints();

    TPZVec<REAL> xi(dim, 0.0);
    TPZFNMatrix<9,REAL> jac(dim,dim),jacinv(dim,dim),axes(dim,3); //jacobian
    REAL detjac;

    TPZVec<STATE> stressHyb(3, 0.0);
    TPZVec<STATE> strainHyb(3, 0.0);
    TPZFNMatrix<9, STATE> D(3, 3, 0.0); 

    // Performing numerical integration
    for (int point = 0; point < npoints; point++) {
        REAL weight;
        intrule->Point(point, xi, weight);
        gel->Jacobian(xi, jac, axes, detjac, jacinv);

        celHyb->Solution(xi, 10, stressHyb);
        celHyb->Solution(xi, 11, strainHyb);

        //matElas->ComputeD(xi, D); //! DID SOMETHING ILEGAL

        //? strain stress
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                energyHyb += strainHyb[i]*stressHyb[j];
            }
        }

        //? strain D strain 
        // for (int i = 0; i < dim; i++) {
        //     for (int j = 0; j < dim; j++) {
        //         energyHyb += strainHyb[i]*D(i,j)*strainHyb[j];
        //     }
        // }

        energyVec[0] += energyHyb*weight*fabs(detjac);
    }
    delete intrule;
    return energyVec;
}

void GetCompEls(TPZGeoMesh* gmesh, TPZCompMesh *cmeshH1, TPZCompMesh *cmeshHyb, TPZVec<TPZCompEl*> &celVecH1, TPZVec<TPZCompEl*> &celVecHyb, std::set<int> matId){

    int64_t nels = gmesh->NElements();
    int64_t nels1 = cmeshH1->NElements();
    int64_t nels2 = cmeshHyb->NElements();
    // celVecH1.Resize(nels);
    // celVecHdiv.Resize(nels);
    

    for(int64_t el = 0; el < nels1; el++){

        TPZCompEl *celH1 = cmeshH1->Element(el);
        TPZGeoEl *gel = celH1->Reference();
        if(!gel) DebugStop();
        int64_t gelId = gel->Index();
        int elMatId = gel->MaterialId();
        if (matId.find(elMatId) == matId.end()) continue;
        //TPZCondensedCompEl *condelH1 = dynamic_cast<TPZCondensedCompEl *>(celH1);

        celVecH1[gelId] = celH1;
    }

    // for(int64_t el = 0; el < nels2; el++){

    //     TPZCompEl *celHyb = cmeshHyb->Element(el);
    //     TPZCondensedCompEl *condelHyb = dynamic_cast<TPZCondensedCompEl *>(celHyb);
    //     if(!condelHyb) continue;
    //     TPZCompEl *refcelHyb = condelHyb->ReferenceCompEl();
    //     int64_t celId = condelHyb->ReferenceIndex();
    //     TPZGeoEl *gel = refcelHyb->Reference();
    //     if(!gel) DebugStop();
    //     int64_t gelId = gel->Index();
    //     int elMatId = gel->MaterialId();
    //     if (matId.find(elMatId) == matId.end()) continue;

    //     celVecHyb[gelId] = celHyb;
    // }

    for (auto gel : gmesh->ElementVec()){

        TPZCompEl *celHyb = gel->Reference();
        int64_t gelId = gel->Index();
        int elMatId = gel->MaterialId();
        if (matId.find(elMatId) == matId.end()) continue;
        if(!celHyb) continue;

        celVecHyb[gelId] = celHyb;
    }
}