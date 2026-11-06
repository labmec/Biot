#include "DynamicProblem.h"
#include "sources.h"

//TODO Maybe post-process of step 0 is wrong, recalculate displacement?
//TODO Performe free dynamic response test (structure that is loaded and then released)
//TODO write some prints throughout the code to clarify the point where it is
//TODO Calculate the time spent in Assemble and Solving and other points of interest 
//TODO Implement non-condensed Newmark
//TODO Implement condensed Newmark static condensation at each time step.
//TODO Newmark schemes for the LM directly
//TODO Check stability, energy, equilibrium, constraint satisfied 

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
    //mySimulation.SetLoadFunction(myLoadFunc); // Assigning loaded static initial state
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
    PermuteSystem(cmesh_mult);
    mySimulation.SolveStaticProblem();

    PermuteSystem(cmesh_mult);
    // The mesh now contains the static state in the new ordering.
    TPZFMatrix<STATE> permutedStaticSolution = cmesh_mult->Solution();
    TPZLinearAnalysis *AnHyb2 = mySimulation.SetAnalysis();
    // Initialize both the new analysis and its mesh from that state.
    AnHyb2->LoadSolution(permutedStaticSolution);

    //mySimulation.SetLoadFunction(ReleaseLoad);  // Release load 
    mySimulation.SetLoadFunctionBC(ReleaseLoadBC); 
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

    const REAL amplitude = 1.0; // load MPa
    const REAL pi = std::acos(-1.);
    const REAL freq = 5.; // frequency Hz
    const REAL omega = 2 * pi * freq; // angular frequency rad/s

    matVal.Zero();
    rhsVal.Fill(0.);
    rhsVal[0] = 0.0;
    rhsVal[1] = -amplitude; // * std::cos(omega * time);
};

void ReleaseLoadBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){ 

    matVal.Zero();
    rhsVal.Fill(0.);
};

void PermuteSystem(TPZCompMesh* cmesh){
    auto *mp = dynamic_cast<TPZMultiphysicsCompMesh *>(cmesh);
    if (!mp) DebugStop();

    // Valid for the current two-space, uncondensed configuration.
    const int64_t nMultiplierConnects = mp->MeshVector()[0]->NConnects();

    // Ordered by the current connect sequence number.
    std::map<int64_t, bool> multiplierBySequence;

    for (int64_t ic = 0; ic < mp->NConnects(); ic++) { 
        const auto &connect = mp->ConnectVec()[ic];
        const int64_t sequence = connect.SequenceNumber();

        if (sequence < 0 || connect.HasDependency() || connect.IsCondensed()) {
            continue;
        }

        multiplierBySequence[sequence] = (ic < nMultiplierConnects);
    }

    TPZVec<int64_t> permutation(mp->NIndependentConnects(), -1);
    int64_t nextSequence = 0;

    // Displacement blocks first, multiplier blocks second.
    for (bool multiplier : {false, true}) {
        for (const auto &[oldSequence, isMultiplier] : multiplierBySequence) {
            if (isMultiplier == multiplier) {
                permutation[oldSequence] = nextSequence++;
            }
        }
    }

    mp->Permute(permutation);
}

    // std::string name = "GK = "; 
    // fMatrix.Print(name.c_str(), std::cout);

