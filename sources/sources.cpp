#include "sources.h"
#include "TPZNullMaterial.h"
#include "TPZLagrangeMultiplierCS.h"
#include "pzelementgroup.h"
#include "TPZMultiphysicsInterfaceEl.h"
#include "TPZElementMatrixT.h"
#include "TPZBndCond.h"
#include <iomanip>
#include <memory>
#ifdef PZ_LOG
#include <log4cxx/logger.h>
#include <log4cxx/basicconfigurator.h>
#endif


// 1. Logging

void InitializeLogging(const json &inputFile){
#ifdef PZ_LOG
    bool pzLog = true;
    if(inputFile.contains("Simulation") && inputFile["Simulation"].contains("PZLog")) pzLog = inputFile["Simulation"]["PZLog"].get<bool>();
    if(pzLog){
        TPZLogger::InitializePZLOG();
        return;
    }
    log4cxx::BasicConfigurator::configure();
    log4cxx::Logger::getRootLogger()->setLevel(log4cxx::Level::getWarn());
    std::cout << "NeoPZ logging off (\"PZLog\": false): warnings and errors to the console only\n";
#endif
}


// 2. Geometric mesh

TPZGeoMesh* GenerateGeoMesh(std::string filename, json inputFile, std::set<int> &matIDvolEls, std::set<int> &matIDBCs, std::string meshName) {

    TPZGmshReader GeometryFine;
    TPZGeoMesh *gmesh;
    REAL l = 1.0;
    GeometryFine.SetCharacteristiclength(l);

    TPZManVector<std::map<std::string,int>,4> dim_name_and_physical_tag(4);

    int dim = inputFile["Dimension"];

    for(auto& domain : inputFile["DomainData"]){
        if(domain.find("Name") == domain.end()) DebugStop();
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


// 3. Initial (geostatic) state

InSituState ReadInSituState(const json &inputFile){

    InSituState state;
    const json insitu = inputFile.contains("InSitu_Stress") ? inputFile["InSitu_Stress"] : json::object();

    auto read = [&](const char *key, REAL &value, REAL def) {
        value = def;
        if(insitu.contains(key)) value = insitu[key].get<REAL>();
        if(value != def) state.active = true;
    };
    read("BulkUnitWeight", state.bulkUnitWeight, 0.);
    read("TopLevel", state.topLevel, 0.);
    read("TopLoad", state.topLoad, 0.);
    read("K0", state.K0, 1.);
    read("FluidGradient", state.fluidGradient, 0.);
    read("ReferenceLevel", state.referenceLevel, 0.);
    read("ReferencePressure", state.referencePressure, 0.);
    read("Biot", state.biot, 1.);
    if(insitu.contains("TectonicStress")){
        for(int i = 0; i < 2; i++){
            state.tectonic[i] = insitu["TectonicStress"][i].get<REAL>();
            if(state.tectonic[i] != 0.) state.active = true;
        }
    }
    if(state.biot <= 0.){
        PZError << "InSitu_Stress: Biot must be positive\n";
        DebugStop();
    }

    for(auto& layer : inputFile["DomainData"]){
        int layId = layer["matId"];
        REAL dp0 = layer.contains("Overpressure") ? layer["Overpressure"].get<REAL>() : 0.;
        REAL dp = layer.contains("PressureStep") ? layer["PressureStep"].get<REAL>() : 0.;
        state.overpressure[layId] = dp0;
        state.pressureStep[layId] = dp;
        if(dp0 != 0. || dp != 0.) state.active = true;
    }

    return state;
}

REAL InitialPorePressure(const InSituState &state, REAL y, REAL overpressure){
    return state.referencePressure + state.fluidGradient * (state.referenceLevel - y) + overpressure;
}

void InitialStress(const InSituState &state, REAL y, REAL overpressure, TPZVec<STATE> &stress0){
    const REAL p0 = InitialPorePressure(state, y, overpressure);
    const REAL Sv = -(state.topLoad + state.bulkUnitWeight * (state.topLevel - y));
    const REAL Sh = state.K0 * (Sv + state.biot * p0) - state.biot * p0;
    stress0.Resize(4);
    stress0[0] = Sh + state.tectonic[0];
    stress0[1] = Sv;
    stress0[2] = state.tectonic[1];
    stress0[3] = Sh;
}

REAL CheckInSituInterfaces(TPZGeoMesh *gmesh, const InSituState &state, REAL tol){

    if(gmesh->Dimension() != 2) return 0.;

    REAL maxJump = 0., maxS0 = 0.;
    int nEdges = 0;
    TPZManVector<STATE,4> S0A(4, 0.), S0B(4, 0.);

    for(TPZGeoEl *gel : gmesh->ElementVec()){
        if(!gel || gel->Dimension() != 2 || gel->HasSubElement()) continue;
        auto itA = state.overpressure.find(gel->MaterialId());
        if(itA == state.overpressure.end()) continue;

        for(int side = gel->NCornerNodes(); side < gel->NSides() - 1; side++){
            TPZGeoElSide gelside(gel, side);
            for(TPZGeoElSide neigh = gelside.Neighbour(); neigh != gelside; neigh = neigh.Neighbour()){
                TPZGeoEl *ngel = neigh.Element();
                if(ngel->Dimension() != 2 || ngel->HasSubElement()) continue;
                if(ngel->MaterialId() <= gel->MaterialId()) continue;
                auto itB = state.overpressure.find(ngel->MaterialId());
                if(itB == state.overpressure.end()) continue;

                nEdges++;
                TPZManVector<REAL,3> x0(3, 0.), x1(3, 0.);
                gmesh->NodeVec()[gelside.SideNodeIndex(0)].GetCoordinates(x0);
                gmesh->NodeVec()[gelside.SideNodeIndex(1)].GetCoordinates(x1);
                const REAL dx = x1[0] - x0[0], dy = x1[1] - x0[1];
                const REAL len = std::sqrt(dx*dx + dy*dy);
                const REAL nx = dy / len, ny = -dx / len;

                for(REAL y : {x0[1], x1[1]}){
                    InitialStress(state, y, itA->second, S0A);
                    InitialStress(state, y, itB->second, S0B);
                    const REAL jx = (S0A[0] - S0B[0]) * nx + (S0A[2] - S0B[2]) * ny;
                    const REAL jy = (S0A[2] - S0B[2]) * nx + (S0A[1] - S0B[1]) * ny;
                    maxJump = std::max(maxJump, std::sqrt(jx*jx + jy*jy));
                    for(int i = 0; i < 3; i++) maxS0 = std::max(maxS0, std::max(std::abs(S0A[i]), std::abs(S0B[i])));
                }
            }
        }
    }

    const REAL rel = (maxS0 > 0.) ? maxJump / maxS0 : maxJump;
    std::cout << "InSitu_Stress: [[S0 n]] on " << nEdges << " layer edges: max " << maxJump
              << ", relative to max |S0| " << rel << std::endl;
    if(rel > tol) {
        std::cout << "WARNING: the initial stress S0 is not in equilibrium across layer interfaces (relative jump "
                  << rel << " > " << tol << "); the superposition misses this unbalanced load" << std::endl;
    }
    return rel;
}


// 4. Boundary-condition functions

static void StressBCRight(const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){

    rhsVal[0] = -0.50*2700*9.81e-6 * (loc[1]) - 2700*9.81e-6*50;
    rhsVal[1] = 0;

    matVal(0,0) = 0;
    matVal(0,1) = 0;
    matVal(1,0) = 0;
    matVal(1,1) = loc[1]/5000;
}

static void StressBCLeft(const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){
    rhsVal[0] = 0.50*2700*9.81e-6 * (loc[1]) + 2700*9.81e-6*50;
    rhsVal[1] = 0;

    matVal(0,0) = 0;
    matVal(0,1) = 0;
    matVal(1,0) = 0;
    matVal(1,1) = loc[1]/5000;
}

std::function<void (const TPZVec<REAL> &, TPZVec<REAL> &, TPZFMatrix<REAL> &)> inSituStressBC(int bcId)
{
    switch (bcId) {
        case 4: return StressBCLeft;
        case 5: return StressBCRight;
        default: DebugStop();
    }
}


// 5. Computational mesh

TPZCompMesh *CreateCompMesh(TPZGeoMesh* gmesh, json inputFile, std::set<int> &matIDpostProcess){

    int fHybridType = inputFile["Simulation"]["ApproximationType"];
    int Dim = inputFile["Dimension"];
    int pOrder = inputFile["Simulation"]["pOrder"];
    int internalOrder = inputFile["Simulation"]["internalOrder"];
    int fNSteps = inputFile["Simulation"]["Steps"];
    int onlyPostProcFault = inputFile["Simulation"]["PostProcFault"];

    std::set<int> layerIds;
    std::set<int> faultIds;
    std::map<int,int> faultZoneIds;
    std::map<int,REAL> Elas;
    std::map<int,REAL> nu;
    std::map<int,REAL> rho;
    std::map<int,REAL> cohesion;
    std::map<int,REAL> friction;
    std::map<int,TPZManVector<double, 3>> preStress;
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};
    struct SlidingData {
        ESlidingLaw law = ESlidingLaw::ResidualStrength;
        TPZManVector<STATE, 3> compliance = TPZManVector<STATE, 3>(3, 0.0);
        REAL penalty = 1.e8, residualCohesion = 0., residualFriction = 0.;
    };
    std::map<int,SlidingData> sliding;
    std::map<int,EFaultActivation> activation;

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs;
    std::map<int,int> bcHyb;
    std::map<int,int> bcTypes;
    std::map<int,TPZFMatrix<REAL>> bcValues1;
    std::map<int,TPZManVector<STATE, 2>> bcValues2;
    TPZFMatrix<STATE> bcValueMat(2,2,1.0);
    TPZManVector<STATE, 2>  bcValueVec = {0.0, 0.0};

    for(auto& layer : inputFile["DomainData"]){
        if(layer.find("Name") == layer.end()) DebugStop();
        int layId = layer["matId"];
        if(layer.find("faultId") != layer.end()) faultZoneIds[layer["matId"]] = layer["faultId"];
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
        if(fault.find("Name") == fault.end()) DebugStop();
        int faultId = fault["matId"];
        faultIds.insert(faultId);
        cohesion[fault["matId"]] = fault["Cohesion"];
        friction[fault["matId"]] = fault["Friction"];
        preStressVec[0] = fault["PreStress"][0];
        preStressVec[1] = fault["PreStress"][1];
        preStressVec[2] = fault["PreStress"][2];
        preStress[fault["matId"]] = preStressVec;
        SlidingData &slide = sliding[faultId];
        const std::string law = fault.value("SlidingLaw", std::string("ResidualStrength"));
        if (law == "ResidualStrength") slide.law = ESlidingLaw::ResidualStrength;
        else if (law == "Compliance") slide.law = ESlidingLaw::Compliance;
        else {
            PZError << "FaultData \"SlidingLaw\" must be \"ResidualStrength\" or \"Compliance\", not \"" << law << "\"\n";
            DebugStop();
        }
        if (fault.find("Compliance") != fault.end()) {
            for (int d = 0; d < Dim; d++) slide.compliance[d] = fault["Compliance"][d];
        }
        else if (slide.law == ESlidingLaw::Compliance) {
            PZError << "FaultData \"SlidingLaw\" : \"Compliance\" needs \"Compliance\" : [Kn, Kt]\n";
            DebugStop();
        }
        slide.penalty = fault.value("SlipPenalty", 1.e8);
        slide.residualCohesion = fault.value("ResidualCohesion", 0.);
        slide.residualFriction = fault.value("ResidualFriction", 0.);
        if (slide.penalty <= 0.) DebugStop();
        const std::string mode = fault.value("Activation", std::string("Criterion"));
        if (mode == "Criterion") activation[faultId] = EFaultActivation::Criterion;
        else if (mode == "SuddenWeakening") activation[faultId] = EFaultActivation::SuddenWeakening;
        else {
            PZError << "FaultData \"Activation\" must be \"Criterion\" or \"SuddenWeakening\", not \"" << mode << "\"\n";
            DebugStop();
        }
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
        if(bc.find("Value1") != bc.end()){
            bcValueMat(0,0) = bc["Value1"][0][0];
            bcValueMat(0,1) = bc["Value1"][0][1];
            bcValueMat(1,0) = bc["Value1"][1][0];
            bcValueMat(1,1) = bc["Value1"][1][1];
            bcValues1[bc["matId"]] = bcValueMat;
        }
    }

    TPZH1ApproxCreator approxCreator(gmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(fHybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard);
        approxCreator.SetHybridizeBoundary();
        approxCreator.SetShouldCondense(true);
    }
    else {
        approxCreator.SetHybridType(HybridizationType::ENone);
        approxCreator.SetShouldCondense(true);
    }
    approxCreator.IsRigidBodySpaces() = true;
    approxCreator.SetDefaultOrder(pOrder);
    approxCreator.SetExtraInternalOrder(internalOrder);

    TPZVec<STATE> fForces(3, 0.0);
    STATE pp = inputFile["InSitu_Stress"]["Pore-Pressure"];
    STATE fxf = inputFile["InSitu_Stress"]["Sigma_H"];
    STATE fyf = inputFile["InSitu_Stress"]["Sigma_v"];
    STATE fzf = inputFile["InSitu_Stress"]["Sigma_h"];
    fForces[0] = fxf;
    fForces[1] = fyf;
    fForces[2] = fzf;

    InSituState inSitu = ReadInSituState(inputFile);

    bool planeStrain = false;
    if(inputFile["Simulation"].contains("PlaneStrain")){
        const json &val = inputFile["Simulation"]["PlaneStrain"];
        planeStrain = val.is_boolean() ? val.get<bool>() : (val.get<int>() != 0);
    }
    int planestress = planeStrain ? 0 : 1;

    TPZElasticity2D *matLayer = nullptr;

    for(int layId : layerIds){
        if(fHybridType) {
            if (Dim == 2) matLayer = new TPZHybridElasticity2D(layId, Elas[layId], nu[layId], fxf, fyf, pp, planestress);
        }
        else {
            if (Dim == 2) matLayer = new TPZElasticity2D(layId, Elas[layId], nu[layId], fxf, fyf, pp, planestress);
        }
        matLayer->SetPreStress(preStress[layId][0], preStress[layId][1], preStress[layId][2], 0.0);
        if(inSitu.active) {
            const REAL dp0 = inSitu.overpressure[layId];
            matLayer->SetBackgroundState([inSitu, dp0](const TPZVec<REAL> &x, TPZVec<STATE> &stress0, STATE &pressure0) {
                InitialStress(inSitu, x[1], dp0, stress0);
                pressure0 = InitialPorePressure(inSitu, x[1], dp0);
            }, inSitu.biot);
        }
        approxCreator.InsertMaterialObject(matLayer);
    }
    if(inSitu.active) CheckInSituInterfaces(gmesh, inSitu);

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
            matLayer->SetLoadFunctionBC();
        }
        approxCreator.InsertMaterialObject(bcDomain, bcHyb[bcId]);
    }

    TPZCompMesh *cmesh;
    std::string CompMeshName;
    if(fHybridType){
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

    if (auto* cmesh_mult = dynamic_cast<TPZMultiphysicsCompMesh*>(cmesh)) {
        auto& meshvec = cmesh_mult->MeshVector();
        TPZCompMesh* flux_mesh = meshvec[0];
        for(int faultId : faultIds){
            TPZNullMaterial<STATE> *matFault0 = new TPZNullMaterial<STATE>(faultId, 1, 2);
            TPZSlipMaterial *matFault = new TPZSlipMaterial(faultId, 1, 2);
            matFault->SetPorePressure(pp, preStress[faultId][0]);
            matFault->SetCriterionParameters(cohesion[faultId], friction[faultId]);
            matFault->SetActivation(activation[faultId]);
            matFault->SetSlidingLaw(sliding[faultId].law);
            matFault->SetCompliance(sliding[faultId].compliance);
            matFault->SetSlipPenalty(sliding[faultId].penalty);
            matFault->SetResidualStrength(sliding[faultId].residualCohesion, sliding[faultId].residualFriction);
            flux_mesh->InsertMaterialObject(matFault0);
            cmesh->InsertMaterialObject(matFault);
            matIDpostProcess.insert(faultId);
        }

        for (int el = 0; el < gmesh->NElements(); el++){

            TPZGeoEl* gel = gmesh->Element(el);

            int elId = gel->MaterialId();

            if (elId != LagMatId) continue;

            if (!onlyPostProcFault) {
                for (int faultId : faultIds) {
                    gel->SetMaterialId(faultId);
                }
                continue;
            }

            TPZGeoElSide edge(gel, gel->NSides() - 1);
            for (int faultId : faultIds) {
                if (edge.HasNeighbour(faultId)) {
                    gel->SetMaterialId(faultId);
                    break;
                }
            }

            for (const auto& zone : faultZoneIds) {
                if (edge.NNeighbours(Dim, std::set<int>{zone.first}) == 2) {
                    gel->SetMaterialId(zone.second);
                    break;
                }
            }
        }

        if (inSitu.active) {
            std::set<int> faultMatIds(faultIds);
            for (const auto& zone : faultZoneIds) faultMatIds.insert(zone.second);
            std::map<int64_t, std::pair<int,int>> sides;
            for (TPZGeoEl *gel : gmesh->ElementVec()) {
                if (!gel || faultMatIds.find(gel->MaterialId()) == faultMatIds.end()) continue;
                std::pair<int,int> layers(-1, -1);
                TPZGeoElSide edge(gel, gel->NSides() - 1);
                for (TPZGeoElSide neigh = edge.Neighbour(); neigh != edge; neigh = neigh.Neighbour()) {
                    TPZGeoEl *ngel = neigh.Element();
                    if (ngel->Dimension() != Dim || ngel->HasSubElement()) continue;
                    if (layerIds.find(ngel->MaterialId()) == layerIds.end()) continue;
                    if (layers.first < 0) layers.first = ngel->MaterialId();
                    else layers.second = ngel->MaterialId();
                }
                if (layers.first < 0) DebugStop();
                sides[gel->Id()] = layers;
            }
            auto layerState = [inSitu](const TPZVec<REAL> &x, int layer, REAL stepFraction,
                                       TPZVec<STATE> &stress0, STATE &pressure) {
                const REAL dp0 = inSitu.overpressure.at(layer);
                InitialStress(inSitu, x[1], dp0, stress0);
                pressure = InitialPorePressure(inSitu, x[1], dp0) + inSitu.pressureStep.at(layer) * stepFraction;
            };
            for (int faultId : faultIds) {
                TPZSlipMaterial *mat = dynamic_cast<TPZSlipMaterial*>(cmesh->FindMaterial(faultId));
                if (!mat) DebugStop();
                mat->FaultStress().SetLayerState(layerState);
                mat->FaultStress().SetSides(sides);
            }
        }
    }

    return cmesh;
}


// 6. Analysis

void SetAnalysis(TPZLinearAnalysis* an, TPZCompMesh* cmesh){

    #ifdef PZ_USING_MKL
    TPZSSpStructMatrix<STATE> matMixed(cmesh);
    #else
    TPZFStructMatrix<STATE> matMixed(cmesh);
    #endif
    matMixed.SetNumThreads(0);
    an->SetStructuralMatrix(matMixed);

    TPZStepSolver<STATE> step;
    step.SetDirect(ELU);
    an->SetSolver(step);

    an->Assemble();
    an->Solve();
}


// 7. Load steps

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
            STATE stepStress = layer["StepStress"][i].get<STATE>();
            STATE preStress = layer["PreStress"][i].get<STATE>();

            preStressVec[i] = preStress + (stepStress) * step / fNSteps;
        }
        preStress[layId] = preStressVec;
    }

    InSituState state = ReadInSituState(inputFile);

    for(int layId : layerIds){
        TPZMaterial* layMat = cmesh->FindMaterial(layId);
        if(!layMat) DebugStop();
        if (Dim == 2) {
            TPZHybridElasticity2D* elasMat = dynamic_cast<TPZHybridElasticity2D*>(layMat);
            const REAL alphaDp = state.biot * state.pressureStep[layId] * step / fNSteps;
            elasMat->SetPreStress(preStress[layId][0] + alphaDp, preStress[layId][1] + alphaDp, preStress[layId][2], alphaDp);
        }
        else if (Dim == 3) {
            if(state.active) {
                PZError << "InSitu_Stress initial state (BulkUnitWeight ... Biot, Overpressure, PressureStep) is 2D only\n";
                DebugStop();
            }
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
                STATE stepStress = fault["StepStress"][i].get<STATE>();
                STATE preStress = fault["PreStress"][i].get<STATE>();

                preStressVec[i] = preStress + (stepStress) * step / fNSteps;
            }
            preStress[faultId] = preStressVec;

            TPZSlipMaterial *matFault = dynamic_cast<TPZSlipMaterial*>(cmesh->FindMaterial(faultId));
            if(!matFault) DebugStop();
            matFault->SetPorePressure(0.0, preStress[faultId][0]);
            matFault->FaultStress().SetStepFraction(REAL(step) / fNSteps);
        }
    }
}


// 8. Fault activation and sliding law

static void CollectAtomicCompEls(TPZCompEl *cel, std::vector<TPZCompEl*> &cels) {
    if (!cel) return;
    if (auto *condensed = dynamic_cast<TPZCondensedCompEl*>(cel)) {
        CollectAtomicCompEls(condensed->ReferenceCompEl(), cels);
        return;
    }
    if (auto *group = dynamic_cast<TPZElementGroup*>(cel)) {
        for (TPZCompEl *sub : group->GetElGroup()) CollectAtomicCompEls(sub, cels);
        return;
    }
    cels.push_back(cel);
}

static std::vector<std::pair<TPZCompEl*, TPZSlipMaterial*>> FaultElements(TPZCompMesh *cmesh) {
    std::vector<TPZCompEl*> cels;
    for (TPZCompEl *cel : cmesh->ElementVec()) CollectAtomicCompEls(cel, cels);
    std::vector<std::pair<TPZCompEl*, TPZSlipMaterial*>> faultEls;
    for (TPZCompEl *cel : cels) {
        TPZSlipMaterial *mat = dynamic_cast<TPZSlipMaterial*>(cel->Material());
        if (mat && cel->Reference()) faultEls.push_back({cel, mat});
    }
    return faultEls;
}

static REAL ElementMean(TPZCompEl *cel, int var) {
    TPZGeoEl *gel = cel->Reference();
    const TPZIntPoints &rule = cel->GetIntegrationRule();
    if (rule.NPoints() < 1) DebugStop();
    TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.);
    TPZManVector<STATE, 3> value(1, 0.);
    TPZFNMatrix<9, REAL> jac, axes, jacinv;
    REAL detjac = 0., weight = 0., length = 0., integral = 0.;
    for (int ip = 0; ip < rule.NPoints(); ip++) {
        rule.Point(ip, qsi, weight);
        gel->Jacobian(qsi, jac, axes, detjac, jacinv);
        cel->Solution(qsi, var, value);
        length += weight * std::abs(detjac);
        integral += weight * std::abs(detjac) * value[0];
    }
    return integral / length;
}

static int ShearSign(TPZCompEl *cel, TPZSlipMaterial *mat) {
    return ElementMean(cel, mat->VariableIndex("SigT")) < 0. ? -1 : 1;
}

int64_t ApplyFaultCohesion(TPZCompMesh* cmesh, int step){

    if (step < 1) return 0;
    int64_t count = 0;
    for (auto &fe : FaultElements(cmesh)) {
        TPZSlipMaterial *mat = fe.second;
        const int64_t gelId = fe.first->Reference()->Id();
        if (mat->Activation() != EFaultActivation::SuddenWeakening || mat->IsSliding(gelId)) continue;
        mat->SetSliding(gelId, ShearSign(fe.first, mat));
        count++;
    }
    return count;
}

int64_t ActivateFailedFaultElements(TPZCompMesh* cmesh, int step, int pass){

    struct Count { int64_t total = 0, sliding = 0, failed = 0; };
    std::map<int, Count> counts;
    struct Failed { TPZSlipMaterial *mat; int64_t gelId; int sign; };
    std::vector<Failed> failed;

    for (auto &fe : FaultElements(cmesh)) {
        TPZCompEl *cel = fe.first;
        TPZSlipMaterial *mat = fe.second;
        if (mat->Activation() != EFaultActivation::Criterion) continue;
        const int64_t gelId = cel->Reference()->Id();
        Count &count = counts[mat->Id()];
        count.total++;
        if (mat->IsSliding(gelId)) { count.sliding++; continue; }
        if (ElementMean(cel, mat->VariableIndex("CFF")) >= 0.) {
            failed.push_back({mat, gelId, ShearSign(cel, mat)});
            count.failed++;
        }
    }

    for (auto &f : failed) f.mat->SetSliding(f.gelId, f.sign);

    for (auto &c : counts) {
        std::cout << "Fault activation: load step " << step << ", pass " << pass << ", fault " << c.first << ": "
                  << c.second.failed << " newly sliding, " << c.second.sliding + c.second.failed << " of "
                  << c.second.total << " elements sliding" << std::endl;
    }
    return static_cast<int64_t>(failed.size());
}

static void SolveWithSlidingLaw(TPZLinearAnalysis* an, TPZCompMesh* cmesh, int step, int pass) {

    SetAnalysis(an, cmesh);

    bool fixedPoint = false;
    for (auto &mat : cmesh->MaterialVec()) {
        auto *fault = dynamic_cast<TPZSlipMaterial*>(mat.second);
        if (fault && fault->TargetDependsOnSolution()) fixedPoint = true;
    }
    if (!fixedPoint) return;

    constexpr int maxIterations = 100;
    constexpr REAL tolerance = 1.e-8;
    for (int iteration = 1; iteration <= maxIterations; iteration++) {
        TPZFMatrix<STATE> previous = an->Solution();
        SetAnalysis(an, cmesh);
        const TPZFMatrix<STATE> &current = an->Solution();
        REAL change = 0., size = 0.;
        for (int64_t i = 0; i < current.Rows(); i++) {
            change = std::max(change, REAL(std::abs(current(i, 0) - previous(i, 0))));
            size = std::max(size, REAL(std::abs(current(i, 0))));
        }
        std::cout << "Fault sliding law: load step " << step << ", pass " << pass << ", iteration " << iteration
                  << ": max|dx| / max|x| = " << change / size << std::endl;
        if (change <= tolerance * size) return;
    }
    std::cout << "Warning: fault sliding law not converged in " << maxIterations << " iterations (load step " << step
              << ", pass " << pass << ")" << std::endl;
}


// 9. Fault kinematics and energy; the solve at one load

using FaultSidesMap = std::map<int64_t, std::pair<TPZCompEl*, TPZCompEl*>>;

static FaultSidesMap FaultSideElements(TPZCompMesh *cmesh) {
    std::vector<TPZCompEl*> cels;
    for (TPZCompEl *cel : cmesh->ElementVec()) CollectAtomicCompEls(cel, cels);
    std::map<TPZGeoEl*, TPZCompEl*> volume;
    for (TPZCompEl *cel : cels) {
        if (cel->Reference() && dynamic_cast<TPZHybridElasticity2D*>(cel->Material())) volume[cel->Reference()] = cel;
    }
    FaultSidesMap sides;
    TPZFNMatrix<9, REAL> jac, axes, jacinv;
    REAL detjac = 0.;
    for (auto &fe : FaultElements(cmesh)) {
        TPZGeoEl *gel = fe.first->Reference();
        TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.), xm(3, 0.);
        gel->CenterPoint(gel->NSides()-1, qsi);
        gel->X(qsi, xm);
        gel->Jacobian(qsi, jac, axes, detjac, jacinv);
        const REAL nx = axes(0,1), ny = -axes(0,0);
        TPZCompEl *plus = nullptr, *minus = nullptr;
        TPZGeoElSide side(gel, gel->NSides()-1);
        for (TPZGeoElSide neigh = side.Neighbour(); neigh != side; neigh = neigh.Neighbour()) {
            auto it = volume.find(neigh.Element());
            if (it == volume.end()) continue;
            TPZGeoEl *vol = neigh.Element();
            TPZManVector<REAL, 3> qc(vol->Dimension(), 0.), xc(3, 0.);
            vol->CenterPoint(vol->NSides()-1, qc);
            vol->X(qc, xc);
            TPZCompEl *&slot = ((xc[0]-xm[0])*nx + (xc[1]-xm[1])*ny > 0.) ? plus : minus;
            if (slot) DebugStop();
            slot = it->second;
        }
        if (!plus || !minus) DebugStop();
        sides[gel->Id()] = {plus, minus};
    }
    return sides;
}

static void DisplacementAt(TPZCompEl *cel, const TPZVec<REAL> &x, TPZVec<STATE> &u) {
    TPZGeoEl *gel = cel->Reference();
    TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.), xd(x), xc(3, 0.), x0(3, 0.);
    gel->CenterPoint(gel->NSides()-1, qsi);
    gel->X(qsi, xc);
    gel->NodePtr(0)->GetCoordinates(x0);
    gel->ComputeXInverse(xd, qsi, 1.e-14);
    TPZManVector<REAL, 3> xq(3, 0.);
    gel->X(qsi, xq);
    REAL dist = 0., size = 0.;
    for (int i = 0; i < 3; i++) {
        dist += (xq[i]-x[i])*(xq[i]-x[i]);
        size += (x0[i]-xc[i])*(x0[i]-xc[i]);
    }
    if (dist > 1.e-20*size) DebugStop();
    cel->Solution(qsi, cel->Material()->VariableIndex("Displacement"), u);
}

static void FaultJump(const FaultSidesMap &sides, int64_t gelId, const TPZVec<REAL> &x, TPZVec<STATE> &jump) {
    auto it = sides.find(gelId);
    if (it == sides.end()) DebugStop();
    TPZManVector<STATE, 3> up(3, 0.), um(3, 0.);
    DisplacementAt(it->second.first, x, up);
    DisplacementAt(it->second.second, x, um);
    for (int i = 0; i < 2; i++) jump[i] = up[i] - um[i];
}

static bool IsHybridNeumannCoupling(TPZCompEl *cel) {
    auto *interface = dynamic_cast<TPZMultiphysicsInterfaceElement*>(cel);
    if (!interface) return false;
    for (TPZCompEl *neighbour : {interface->LeftElement(), interface->RightElement()}) {
        if (!neighbour) continue;
        auto *bc = dynamic_cast<TPZBndCondT<STATE>*>(neighbour->Material());
        if (bc && bc->Type() == 1) return true;
    }
    return false;
}

static REAL BulkPotential(TPZCompMesh *cmesh) {
    std::vector<TPZCompEl*> cels;
    for (TPZCompEl *cel : cmesh->ElementVec()) CollectAtomicCompEls(cel, cels);
    const TPZFMatrix<STATE> &sol = cmesh->Solution();
    REAL potential = 0.;
    for (TPZCompEl *cel : cels) {
        TPZMaterial *mat = cel->Material();
        if (dynamic_cast<TPZMultiphysicsInterfaceElement*>(cel)) {
            if (!IsHybridNeumannCoupling(cel)) continue;
        } else if (dynamic_cast<TPZBndCond*>(mat)) {
            auto *mp = dynamic_cast<TPZMultiphysicsElement*>(cel);
            if (!mp || mp->Element(0)) continue;
        } else if (!dynamic_cast<TPZHybridElasticity2D*>(mat)) {
            continue;
        }
        TPZElementMatrixT<STATE> ek(cmesh, TPZElementMatrix::EK), ef(cmesh, TPZElementMatrix::EF);
        cel->CalcStiff(ek, ef);
        const int64_t n = ek.fMat.Rows();
        TPZFNMatrix<200, STATE> xel(n, 1, 0.);
        for (int ic = 0; ic < ek.fConnect.size(); ic++) {
            const int64_t seq = cmesh->ConnectVec()[ek.fConnect[ic]].SequenceNumber();
            const int64_t pos = cmesh->Block().Position(seq), size = cmesh->Block().Size(seq);
            if (size != ek.fBlock.Size(ic)) DebugStop();
            const int64_t loc = ek.fBlock.Position(ic);
            for (int64_t i = 0; i < size; i++) xel(loc+i, 0) = sol(pos+i, 0);
        }
        for (int64_t i = 0; i < n; i++) {
            STATE kx = 0.;
            for (int64_t j = 0; j < n; j++) kx += ek.fMat(i, j) * xel(j, 0);
            potential += 0.5 * xel(i, 0) * kx - ef.fMat(i, 0) * xel(i, 0);
        }
    }
    return potential;
}

struct FaultPointState {
    REAL weight = 0., tx = 0., ty = 0.;
    STATE lambda[2] = {0., 0.}, traction[2] = {0., 0.}, jump[2] = {0., 0.};
};
struct FaultElementState {
    int faultId = 0;
    bool sliding = false;
    int sign = 0;
    std::vector<FaultPointState> points;
};
struct FaultEnergyState {
    REAL potential = 0.;
    std::map<int64_t, FaultElementState> elements;
};

static FaultEnergyState CaptureFaultState(TPZCompMesh *cmesh, const FaultSidesMap &sides) {
    constexpr int ruleOrder = 12;
    FaultEnergyState state;
    state.potential = BulkPotential(cmesh);
    TPZFNMatrix<9, REAL> jac, axes, jacinv;
    REAL detjac = 0., weight = 0.;
    for (auto &fe : FaultElements(cmesh)) {
        TPZCompEl *cel = fe.first;
        TPZSlipMaterial *mat = fe.second;
        TPZGeoEl *gel = cel->Reference();
        if (gel->Dimension() != 1) DebugStop();
        FaultElementState &element = state.elements[gel->Id()];
        element.faultId = mat->Id();
        element.sliding = mat->IsSliding(gel->Id());
        element.sign = mat->SlipSign(gel->Id());
        std::unique_ptr<TPZIntPoints> rule(gel->CreateSideIntegrationRule(gel->NSides()-1, ruleOrder));
        const int varLambda = mat->VariableIndex("Lambda"), varTraction = mat->VariableIndex("Traction");
        TPZManVector<REAL, 3> qsi(1, 0.), x(3, 0.);
        TPZManVector<STATE, 3> lambda(3, 0.), traction(3, 0.), jump(3, 0.);
        for (int ip = 0; ip < rule->NPoints(); ip++) {
            rule->Point(ip, qsi, weight);
            gel->Jacobian(qsi, jac, axes, detjac, jacinv);
            gel->X(qsi, x);
            cel->Solution(qsi, varLambda, lambda);
            cel->Solution(qsi, varTraction, traction);
            FaultJump(sides, gel->Id(), x, jump);
            FaultPointState point;
            point.weight = weight * std::abs(detjac);
            point.tx = axes(0,0);
            point.ty = axes(0,1);
            for (int i = 0; i < 2; i++) {
                point.lambda[i] = lambda[i];
                point.traction[i] = traction[i];
                point.jump[i] = jump[i];
            }
            element.points.push_back(point);
        }
    }
    return state;
}

static void WriteFaultEnergy(std::ostream &out, int step, const FaultEnergyState &state0, const FaultEnergyState &state1) {

    struct Sums {
        int64_t elements = 0, sliding = 0, newSliding = 0, backSlip = 0;
        REAL lambdaWork = 0., s0Work = 0., friction = 0., slip = 0., slidingLength = 0., maxSlip = 0.;
    };
    std::map<int, Sums> faults;
    std::vector<std::pair<int, REAL>> directedSlip;

    for (auto &e1 : state1.elements) {
        auto it = state0.elements.find(e1.first);
        if (it == state0.elements.end() || it->second.points.size() != e1.second.points.size()) DebugStop();
        const FaultElementState &el0 = it->second, &el1 = e1.second;
        Sums &f = faults[el1.faultId];
        f.elements++;
        if (el1.sliding) f.sliding++;
        if (el1.sliding && !el0.sliding) f.newSliding++;
        REAL elementSlip = 0., elementLength = 0.;
        for (size_t ip = 0; ip < el1.points.size(); ip++) {
            const FaultPointState &p0 = el0.points[ip], &p1 = el1.points[ip];
            const REAL w = p1.weight;
            const REAL dj[2] = {p1.jump[0] - p0.jump[0], p1.jump[1] - p0.jump[1]};
            for (int a = 0; a < 2; a++) {
                f.lambdaWork += w * 0.5 * (p0.lambda[a] + p1.lambda[a]) * dj[a];
                f.s0Work += w * (p1.traction[a] - p1.lambda[a]) * dj[a];
            }
            const REAL ds = dj[0]*p1.tx + dj[1]*p1.ty;
            const REAL tau1 = p1.traction[0]*p1.tx + p1.traction[1]*p1.ty;
            f.friction += w * tau1 * ds;
            elementSlip += w * ds;
            elementLength += w;
        }
        if (el1.sliding) {
            f.slip += std::abs(elementSlip);
            f.slidingLength += elementLength;
            f.maxSlip = std::max(f.maxSlip, std::abs(elementSlip) / elementLength);
            directedSlip.push_back({el1.faultId, el1.sign * elementSlip / elementLength});
        }
    }
    for (auto &d : directedSlip) {
        Sums &f = faults[d.first];
        if (d.second < -1.e-6 * f.maxSlip) f.backSlip++;
    }

    if (step == 0) {
        out << "# Fault energy of the event at each load step: state 0 = this load with the active set of the previous load,"
            << "\n# state 1 = converged at this load (Formulation-Review.txt 17.9). Per unit thickness; tension positive."
            << "\n# Released = LambdaWork + S0Work = int 1/2 (T0 + T1) . d[u]; Friction = int tau1 ds;"
            << " Remainder = Released - Friction;"
            << "\n# MeanSlip = mean |ds| over the sliding elements; BulkRelease = Pi0 - Pi1 (bulk);"
            << " IdentityDiff = BulkRelease - LambdaWork (all faults; zero up to round-off)"
            << "\nStep\tFault\tElements\tSliding\tNewSliding\tBackSlip\tReleased\tLambdaWork\tS0Work\tFriction\tRemainder"
            << "\tMeanSlip\tBulkRelease\tIdentityDiff" << std::endl;
    }
    Sums all;
    out << std::scientific << std::setprecision(12);
    auto writeLine = [&out, step](const std::string &name, const Sums &f) {
        const REAL released = f.lambdaWork + f.s0Work;
        out << step << "\t" << name << "\t" << f.elements << "\t" << f.sliding << "\t" << f.newSliding << "\t"
            << f.backSlip << "\t" << released << "\t" << f.lambdaWork << "\t" << f.s0Work << "\t" << f.friction << "\t"
            << released - f.friction << "\t" << (f.slidingLength > 0. ? f.slip / f.slidingLength : 0.);
    };
    for (auto &f : faults) {
        writeLine(std::to_string(f.first), f.second);
        out << "\t-\t-" << std::endl;
        all.elements += f.second.elements;
        all.sliding += f.second.sliding;
        all.newSliding += f.second.newSliding;
        all.backSlip += f.second.backSlip;
        all.lambdaWork += f.second.lambdaWork;
        all.s0Work += f.second.s0Work;
        all.friction += f.second.friction;
        all.slip += f.second.slip;
        all.slidingLength += f.second.slidingLength;
        if (f.second.backSlip > 0) {
            std::cout << "Warning: load step " << step << ", fault " << f.first << ": " << f.second.backSlip
                      << " sliding elements slip against their shear direction (back-slip)" << std::endl;
        }
    }
    const REAL bulkRelease = state0.potential - state1.potential;
    writeLine("all", all);
    out << "\t" << bulkRelease << "\t" << bulkRelease - all.lambdaWork << std::endl;
    out << std::defaultfloat;

    const REAL scale = std::max(std::abs(bulkRelease), std::abs(all.lambdaWork));
    std::cout << "Fault energy: load step " << step << ": released " << all.lambdaWork + all.s0Work
              << ", bulk Pi0 - Pi1 = " << bulkRelease << ", fault lambda work = " << all.lambdaWork;
    if (scale > 0.) std::cout << " (relative difference " << (bulkRelease - all.lambdaWork) / scale << ")";
    std::cout << std::endl;
}

void SolveFaultProblem(TPZLinearAnalysis* an, TPZCompMesh* cmesh, int step, std::ostream &faultEnergy){

    auto sides = std::make_shared<const FaultSidesMap>(FaultSideElements(cmesh));
    for (auto &m : cmesh->MaterialVec()) {
        if (auto *fault = dynamic_cast<TPZSlipMaterial*>(m.second)) {
            fault->SetJumpFunction([sides](int64_t gelId, const TPZVec<REAL> &x, TPZVec<STATE> &jump) {
                FaultJump(*sides, gelId, x, jump);
            });
        }
    }

    SolveWithSlidingLaw(an, cmesh, step, 0);
    const FaultEnergyState state0 = CaptureFaultState(cmesh, *sides);
    int pass = 1;
    if (ApplyFaultCohesion(cmesh, step) > 0) SolveWithSlidingLaw(an, cmesh, step, pass++);
    for (; ActivateFailedFaultElements(cmesh, step, pass) > 0; pass++) SolveWithSlidingLaw(an, cmesh, step, pass);

    std::map<int, int64_t> tension;
    for (auto &fe : FaultElements(cmesh)) {
        TPZSlipMaterial *mat = fe.second;
        if (mat->SlidingLaw() != ESlidingLaw::ResidualStrength || !mat->IsSliding(fe.first->Reference()->Id())) continue;
        if (ElementMean(fe.first, mat->VariableIndex("SigNEff")) >= 0.) tension[mat->Id()]++;
    }
    for (auto &t : tension) {
        std::cout << "Warning: load step " << step << ", fault " << t.first << ": " << t.second
                  << " sliding elements with sigma'_n >= 0 (tension); normal continuity kept" << std::endl;
    }

    WriteFaultEnergy(faultEnergy, step, state0, CaptureFaultState(cmesh, *sides));
}


// 10. Post-processing

void GetCompEls(TPZGeoMesh* gmesh, TPZCompMesh* cmeshHyb, TPZStack<TPZCompEl*> &celVecHyb, std::set<int> &matIds){
    celVecHyb.Resize(0);

    gmesh->ResetReference();
    cmeshHyb->LoadReferences();

    for (auto* gel : gmesh->ElementVec()) {
        if (!gel || gel->HasSubElement() ||
            gel->Dimension() != cmeshHyb->Dimension() ||
            matIds.find(gel->MaterialId()) == matIds.end()) {
            continue;
        }

        auto* cel = dynamic_cast<TPZMultiphysicsElement*>(gel->Reference());
        if (!cel || cel->Mesh() != cmeshHyb) {
            DebugStop();
        }

        celVecHyb.Push(cel);
    }
}

TPZVec<REAL> ComputeError(TPZVec<TPZCompEl*> &celVecHyb, TPZFMatrix<STATE> &elSolMat){

    REAL error = 0;
    REAL elerror = 0;
    REAL energyH1 = 0;
    REAL energyHyb = 0;
    TPZVec<STATE> errorVec(1, 0.0);
    TPZVec<STATE> energyVec(2, 0.0);
    TPZVec<STATE> elenergyVec(2, 0.0);

    int nelsHyb = celVecHyb.size();

    for(int el = 0; el < nelsHyb; el++){

        if(!celVecHyb[el]) continue;

        elenergyVec = CalcElementEnergy(celVecHyb[el]);
        energyH1 += elenergyVec[0];
        energyHyb += elenergyVec[0];
    }

    energyVec[0] = (1./2.)*energyH1;
    energyVec[1] = (1./2.)*energyHyb;

    return energyVec;
}

TPZVec<REAL> CalcElementEnergy(TPZCompEl* celHyb){

    TPZVec<REAL> energyVec(2, 0.0);
    if(!celHyb) {
        std::cout << "No computational element found!\n";
        return energyVec;
    }

    int dim = celHyb->Dimension();
    int matId = celHyb->Reference()->MaterialId();

    TPZMaterial *matHyb = celHyb->Material();

    TPZHybridElasticity2D *matElasHyb = dynamic_cast<TPZHybridElasticity2D*>(matHyb);

    TPZGeoEl *gel = celHyb->Reference();
    TPZIntPoints *intrule = gel->CreateSideIntegrationRule(gel->NSides()-1, 2);

    const auto &rule = celHyb->GetIntegrationRule();
    const int npoints = rule.NPoints();

    TPZVec<REAL> xi(dim, 0.0), x(3, 0.0);
    TPZFNMatrix<9,REAL> jac(dim,dim),jacinv(dim,dim),axes(dim,3);
    REAL detjac;

    TPZVec<STATE> stressHyb(3, 0.0);
    TPZVec<STATE> strainHyb(3, 0.0);
    TPZFNMatrix<9, STATE> D(3, 3, 0.0), Ddec(3, 3, 0.0);
    TPZFNMatrix<9, STATE> C;

    for (int point = 0; point < npoints; point++) {
        REAL weight;
        rule.Point(point, xi, weight);
        gel->Jacobian(xi, jac, axes, detjac, jacinv);
        gel->X(xi, x);

        celHyb->Solution(xi, 10, stressHyb);
        celHyb->Solution(xi, 11, strainHyb);

        matElasHyb->ComputeD(x, D);
        Ddec = D;
        Ddec.Inverse(C, ENoDecompose);

        REAL energyHyb = 0.;

        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                energyHyb += stressHyb[i]*C(i,j)*stressHyb[j];
            }
        }

        energyVec[0] += energyHyb*weight*fabs(detjac);
    }
    delete intrule;
    return energyVec;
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
                if (dx < 0) {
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

	    TPZIntPoints *integ = gel->CreateSideIntegrationRule(gel->NSides()-1,4);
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
                TPZTransform<> transf1 = gelside.NeighbourSideTransform(neighSide);
                TPZTransform<> transf2 = neighEl->SideToSideTransform(neighSide.Side(),neighEl->NSides()-1);
                TPZTransform<> transf = transf2.Multiply(transf1);
		        transf.Apply(pt, xi);

                cel = neighEl->Reference();
                if (!cel)
                    continue;
                cel->Solution(xi, 30, sigH);
                cel->Solution(xi, 31, sigV);
                cel->Solution(xi, 32, pp);
                cel->Solution(xi, 9, displacement);
                postProc[1] = displacement[1];
                postProc[0] = displacement[0];
                neighEl->X(xi, xreal);
            }
            else{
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


// 11. Unused (3D)

TPZGeoMesh* ExtrudeMesh(TPZGeoMesh* finegmesh, REAL thickness, int numLayers, std::set<int> &matIdBCs, std::string meshName){

    TPZExtendGridDimension extedGrid(finegmesh, thickness);

    int lastId = *matIdBCs.rbegin();

    TPZGeoMesh* gmesh = extedGrid.ExtendedMesh(numLayers, lastId+1, lastId+2);

    gmesh->SetName(meshName);

    return gmesh;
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
    std::map<int,REAL> Elas;
    std::map<int,REAL> nu;
    std::map<int,REAL> cohesion;
    std::map<int,REAL> friction;
    std::map<int,TPZManVector<double, 3>> preStress;
    TPZManVector<double, 3>  preStressVec = {0.0, 0.0, 0.0};

    std::set<int> bcIds;
    std::map<int,int> bcForcingFuncs;
    std::map<int,int> bcHyb;
    std::map<int,int> bcTypes;
    std::map<int,TPZFMatrix<REAL>> bcValues1;
    std::map<int,TPZManVector<STATE, 3>> bcValues2;
    TPZFMatrix<STATE> bcValueMat(Dim,Dim,0.0);
    TPZManVector<STATE, 3>  bcValueVec = {0.0, 0.0, 0.0};

    for(auto& layer : inputFile["DomainData"]){
        if(layer.find("Name") == layer.end()) DebugStop();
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
        if(fault.find("Name") == fault.end()) DebugStop();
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

    TPZH1ApproxCreator approxCreator(gmesh);
    approxCreator.SetProbType(ProblemType::EElastic);
    if(HybridType) {
        approxCreator.SetHybridType(HybridizationType::EStandard);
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

    TPZVec<STATE> fForces(Dim, 0.0);
    STATE pp = inputFile["InSitu_Stress"]["Pore-Pressure"];
    STATE fxf = inputFile["InSitu_Stress"]["Sigma_H"];
    STATE fyf = inputFile["InSitu_Stress"]["Sigma_v"];
    STATE fzf = inputFile["InSitu_Stress"]["Sigma_h"];
    fForces[0] = fxf;
    fForces[1] = fyf;
    fForces[2] = fzf;

    TPZElasticity3D *matLayer = nullptr;

    for(int layId : layerIds){
        if(HybridType) {

            matLayer = new TPZHybridElasticity3D(layId, Elas[layId], nu[layId], fForces);
        }
        else {
            matLayer = new TPZElasticity3D(layId, Elas[layId], nu[layId], fForces);
        }
        matLayer->SetPreStress(preStress[layId][0], preStress[layId][1], 0.0, preStress[layId][2]);
        approxCreator.InsertMaterialObject(matLayer);
    }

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
            matLayer->SetLoadFunctionBC();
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
            matFrac->SetCriterionParameters(cohesion[faultId], friction[faultId]);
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
