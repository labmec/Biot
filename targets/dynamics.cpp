#include "DynamicProblem.h"
#include "sources.h"


void myLoadFunc(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);

int main(int argc, char* argv[]) {

#ifdef PZ_LOG
    TPZLogger::InitializePZLOG();
#endif

//------------------------------ Reading input file ---------------------------------------
    std::string filepath = (argc > 1) ? argv[1] : "/home/marina/programming/Biot-Research/Biot/Inputs/Test-Dynamic.json";

    std::ifstream filejson(filepath);

    if (!filejson) {
        std::cerr << "Could not open: " << filepath << '\n';
        DebugStop();
    }

    json fInputFile = json::parse(filejson, nullptr, true, true, true);

    DynamicSimulation mySimulation(fInputFile);

//-------------------------------- Geometric Mesh -------------------------------------------
    std::set<int> volElsID, bcElsID;    
    TPZGeoMesh *gmesh = mySimulation.GenerateGeoMesh();
    PrintGeoMesh(gmesh);

//-------------------------------- Computational Mesh ---------------------------------------
    mySimulation.SetLoadFunction(myLoadFunc);
    mySimulation.SetLoadFunctionBC(myLoadFuncBC);
    TPZCompMesh *cmesh_mult = mySimulation.CreateCompMesh();
    PrintCompMesh(cmesh_mult);

//------------------------------------- Analysis --------------------------------------------
    TPZLinearAnalysis *AnHyb = mySimulation.SetAnalysis();
    PrintCompMesh(cmesh_mult);
    PrintGeoMesh(gmesh);

    const REAL fTimeStep = fInputFile["Simulation"]["TimeStep"];
    const REAL fNSteps = fInputFile["Simulation"]["NumSteps"];
    mySimulation.SetTimeStep(fTimeStep); 
    mySimulation.SetNumSteps(fNSteps);
    mySimulation.Initialize();
    mySimulation.NewmarkMethod();

//------------------------------ Post-Process / Save Results  ------------------------------

}


void myLoadFunc(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res){ //TODO CHECK

    const REAL amplitude = 1.;
    const REAL omega = 10.;
    res.Fill(0.);
    res[1] = -amplitude * std::sin(omega * time);
};

// load that smoothly ramps to its final traction
// void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){

//     const REAL tractionMagnitude = 1.; // Force per unit area.
//     const REAL rampTime = 0.1;
//     const REAL pi = std::acos(-1.);

//     const REAL t = time;
//     const REAL ramp = t < rampTime ? 0.5 * (1. - std::cos(pi * t / rampTime)) : 1.;

//     rhsVal.Fill(0.);
//     rhsVal[0] = 0.0;
//     rhsVal[1] = -tractionMagnitude * ramp;
// };

void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){

    const REAL amplitude = 10.; // load Pa
    const REAL pi = std::acos(-1.);
    const REAL freq = 5.; // frequency Hz
    const REAL omega = 2 * pi * freq; // angular frequency rad/s

    rhsVal.Fill(0.);
    rhsVal[0] = 0.0;
    rhsVal[1] = -amplitude * std::cos(omega * time);
};