#include "DynamicProblem.h"
#include "sources.h"

void myLoadFunc(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void ReleaseLoad(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);
void ReleaseLoadBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);
void PermuteSystem(TPZCompMesh* cmesh);

int main(int argc, char* argv[]) {

#ifdef PZ_LOG
    TPZLogger::InitializePZLOG();
#endif

//------------------------------ Reading input file ---------------------------------------
    std::string filepath = (argc > 1) ? argv[1] : "/home/marina/programming/Biot-Research/Biot/Inputs/Dynamic-LongBar.json";

    std::ifstream filejson(filepath);

    if (!filejson) {
        std::cerr << "Could not open: " << filepath << '\n';
        DebugStop();
    }

    json fInputFile = json::parse(filejson, nullptr, true, true, true);

    DynamicSimulation mySimulation(fInputFile);

//-------------------------------- Geometric Mesh -------------------------------------------
    std::set<int> volElsID, bcElsID;    
    TPZGeoMesh *gmesh1D = mySimulation.Generate1DGeoMesh(1.0, 8);
    PrintGeoMesh(gmesh1D);

//-------------------------------- Computational Mesh ---------------------------------------
    TPZCompMesh *cmesh = mySimulation.CreateGeneralCompMesh();
    PrintCompMesh(cmesh);

//------------------------------------- Analysis --------------------------------------------
    TPZLinearAnalysis *An = mySimulation.SetAnalysis();
    PrintCompMesh(cmesh);
    PrintGeoMesh(gmesh1D);

    REAL fTimeStep = fInputFile["Simulation"]["TimeStep"];
    REAL fNSteps = fInputFile["Simulation"]["NumSteps"];
    fTimeStep = fInputFile["Simulation"]["TimeStep"];
    fNSteps = fInputFile["Simulation"]["NumSteps"];
    mySimulation.SetTimeStep(fTimeStep); 
    mySimulation.SetNumSteps(fNSteps);
    //mySimulation.SolveStaticProblem();

    // Initial displacement/velocity: input block "InitialConditions" (projected in Initialize)
    mySimulation.Initialize();
    mySimulation.NewmarkMethod();

//------------------------------ Post-Process / Save Results  ------------------------------

}


void myLoadFunc(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res){ //TODO CHECK

    const REAL amplitude = 1.0e-3; // load MPa
    const REAL pi = std::acos(-1.);
    const REAL freq = 10.0; // frequency Hz
    const REAL omega = 2 * pi * freq; // angular frequency rad/s
    res.Fill(0.);
    res[1] = -amplitude * std::sin(omega * time);
};

void ReleaseLoad(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res){ 

    res.Fill(0.);
};

void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){

    const REAL amplitude = 1.0; // load MPa
    const REAL pi = std::acos(-1.);
    const REAL freq = 5.; // frequency Hz
    const REAL omega = 2 * pi * freq; // angular frequency rad/s

    matVal.Zero();
    rhsVal.Fill(0.);
    rhsVal[0] = -amplitude; // * std::cos(omega * time);
};

void ReleaseLoadBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){ 

    matVal.Zero();
    rhsVal.Fill(0.);
};


