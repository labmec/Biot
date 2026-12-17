#include "DynamicProblem.h"
#include "sources.h"

void myLoadFunc(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void ReleaseLoad(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);
void ReleaseLoadBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);
void PermuteSystem(TPZCompMesh* cmesh);
void InitialDisplacement(const TPZVec<REAL> &x, TPZVec<STATE> &u0);
void InitialVelocity(const TPZVec<REAL> &x, TPZVec<STATE> &v0);
void ExactFirstMode(const TPZVec<REAL> &x, REAL t, REAL waveSpeed, TPZVec<STATE> &u, TPZVec<STATE> &v, TPZFMatrix<STATE> &gradU);

const REAL barLength = 1.0;
const REAL modeAmplitude = 0.01; // amplitude A of the first mode
REAL modePhase = 0.;             // phase phi of the first mode (rad), from "Simulation":{"ModePhaseDeg"}; 0 = start at rest
REAL modeOmega = 0.;             // angular frequency w = c k of the first mode, set in main

int main(int argc, char* argv[]) {

//------------------------------ Reading input file ---------------------------------------
    // Usage: Dynamics1D [input.json] [number of elements] [pOrder]
    // (defaults: Inputs/Dynamic-LongBar.json, 4 elements, the "pOrder" of the input)
    std::string filepath = (argc > 1) ? argv[1] : "/home/marina/programming/Biot-Research/Biot/Inputs/Dynamic-LongBar.json";
    const int nEls = (argc > 2) ? std::atoi(argv[2]) : 4;
    if (nEls < 1) {
        std::cerr << "Invalid number of elements: " << (argc > 2 ? argv[2] : "") << '\n';
        DebugStop();
    }
    const int pOrderArg = (argc > 3) ? std::atoi(argv[3]) : 0;
    if (argc > 3 && pOrderArg < 1) {
        std::cerr << "Invalid polynomial order: " << argv[3] << '\n';
        DebugStop();
    }

    std::ifstream filejson(filepath);

    if (!filejson) {
        std::cerr << "Could not open: " << filepath << '\n';
        DebugStop();
    }

    json fInputFile = json::parse(filejson, nullptr, true, true, true);
    InitializeLogging(fInputFile); // "Simulation":{"PZLog"}, default true

    if (pOrderArg > 0) fInputFile["Simulation"]["pOrder"] = pOrderArg;
    const int pOrder = fInputFile["Simulation"]["pOrder"];

    // Output names carry the order and the mesh size: <MeshName>-p<p>-nel<N>.<step>.vtk, <MeshName>-p<p>-nel<N>_Energy.txt, ...
    fInputFile["MeshName"] = fInputFile["MeshName"].get<std::string>() + "-p" + std::to_string(pOrder) + "-nel" + std::to_string(nEls);
    std::cout << "Input: " << filepath << "\nElements: " << nEls << ", pOrder: " << pOrder << "\n";

    DynamicSimulation mySimulation(fInputFile);

//-------------------------------- Geometric Mesh -------------------------------------------
    std::set<int> volElsID, bcElsID;
    TPZGeoMesh *gmesh1D = mySimulation.Generate1DGeoMesh(barLength, nEls);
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

    // Test: free vibration of the fixed-free bar in its first mode with phase phi,
    // u = A sin(kx) cos(wt + phi), so u0 = A sin(kx) cos(phi) and v0 = -A w sin(kx) sin(phi).
    // Wave speed c = sqrt(E/rho) of the bar (one material), k = pi/(2L), w = c k.
    const REAL young = fInputFile["DomainData"][0]["Young"];
    const REAL density = fInputFile["DomainData"][0]["Density"];
    const REAL waveSpeed = std::sqrt(young / density);
    const REAL pi = std::acos(-1.);
    modeOmega = waveSpeed * pi / (2. * barLength);
    modePhase = fInputFile["Simulation"].value("ModePhaseDeg", 0.0) * pi / 180.;

    const REAL period = 2. * pi / modeOmega;
    const REAL finalTime = fNSteps * fTimeStep;
    std::cout << "First mode: period T = " << period << ", simulated time = " << finalTime
              << " (" << finalTime / period << " periods, " << period / fTimeStep << " steps per period)\n";
    if (finalTime < period * (1. - 1.e-12)) {
        std::cout << "WARNING: the simulation is shorter than one period of the first mode\n";
    }

    // Initial displacement/velocity: projected onto the H1 space in Initialize().
    // u0 is used when "InitialConditionFunc" is true; v0 is always projected (zero when phi = 0).
    mySimulation.SetInitialDisplacementFunction(InitialDisplacement);
    mySimulation.SetInitialVelocityFunction(InitialVelocity);

    // Exact solution, used for the errors when "EnergyAnalysis" is true.
    mySimulation.SetExactSolution([waveSpeed](const TPZVec<REAL> &x, REAL t, TPZVec<STATE> &u, TPZVec<STATE> &v, TPZFMatrix<STATE> &gradU){
        ExactFirstMode(x, t, waveSpeed, u, v, gradU);
    });
    mySimulation.Initialize();
    mySimulation.NewmarkMethod();

//------------------------------ Post-Process / Save Results  ------------------------------

}


// First mode of the fixed-free bar at t = 0: u0 = A sin(pi x / (2L)) cos(phi)
void InitialDisplacement(const TPZVec<REAL> &x, TPZVec<STATE> &u0){

    const REAL pi = std::acos(-1.);
    u0.Fill(0.);
    u0[0] = modeAmplitude * std::sin(pi * x[0] / (2. * barLength)) * std::cos(modePhase);
}

// Free vibration of the fixed-free bar in the first mode:
// u = A sin(kx) cos(wt + phi), k = pi/(2L), w = c k  (u(0) = 0, du/dx(L) = 0)
void ExactFirstMode(const TPZVec<REAL> &x, REAL t, REAL waveSpeed, TPZVec<STATE> &u, TPZVec<STATE> &v, TPZFMatrix<STATE> &gradU){

    const REAL pi = std::acos(-1.);
    const REAL k = pi / (2. * barLength);
    const REAL omega = waveSpeed * k;
    u.Fill(0.);
    v.Fill(0.);
    gradU.Zero();
    u[0] = modeAmplitude * std::sin(k * x[0]) * std::cos(omega * t + modePhase);
    v[0] = -modeAmplitude * omega * std::sin(k * x[0]) * std::sin(omega * t + modePhase);
    gradU(0, 0) = modeAmplitude * k * std::cos(k * x[0]) * std::cos(omega * t + modePhase);
}

// First mode at t = 0: v0 = -A w sin(pi x / (2L)) sin(phi)
void InitialVelocity(const TPZVec<REAL> &x, TPZVec<STATE> &v0){

    const REAL pi = std::acos(-1.);
    v0.Fill(0.);
    v0[0] = -modeAmplitude * modeOmega * std::sin(pi * x[0] / (2. * barLength)) * std::sin(modePhase);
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


