#include "DynamicProblem.h"
#include "sources.h"
#include <algorithm>

void InitialDisplacement(const TPZVec<REAL> &x, TPZVec<STATE> &u0);
void InitialVelocity(const TPZVec<REAL> &x, TPZVec<STATE> &v0);
void ExactFirstMode(const TPZVec<REAL> &x, REAL t, REAL waveSpeed, TPZVec<STATE> &u, TPZVec<STATE> &v, TPZFMatrix<STATE> &gradU);
STATE ExactFirstModeFaceWork(const TPZVec<REAL> &xa, const TPZVec<REAL> &xb, const TPZVec<REAL> &normal, REAL tn, REAL tn1,
                             REAL young);

const REAL barLength = 1.0;      // L of Meshes/Bar2D.geo
const REAL modeAmplitude = 0.01; // amplitude A of the first mode
REAL modePhase = 0.;             // phase phi of the first mode (rad), from "Simulation":{"ModePhaseDeg"}; 0 = start at rest
REAL modeOmega = 0.;             // angular frequency w = c k of the first mode, set in main

// Element energy balance (<MeshName>_ElementEnergy.txt, Formulation-Review.txt section 15): full hybrid only,
// skipped for H1
const bool elementEnergyBalance = true;

int main(int argc, char* argv[]) {

//------------------------------ Reading input file ---------------------------------------
    // Usage: DynamicsBar2D [input.json] [nx] [pOrder] [internalOrder]
    // nx selects the mesh Bar2D-nx<nx>.msh in the folder of the input's "MeshDirectory" (default: that mesh itself);
    // pOrder and internalOrder override the input (defaults: the values of the input).
    std::string filepath = (argc > 1) ? argv[1] : "/home/marina/programming/Biot-Research/Biot/Inputs/Dynamic-Bar2D.json";
    const int nx = (argc > 2) ? std::atoi(argv[2]) : 0;
    if (argc > 2 && nx < 1) {
        std::cerr << "Invalid nx: " << argv[2] << '\n';
        DebugStop();
    }
    const int pOrderArg = (argc > 3) ? std::atoi(argv[3]) : 0;
    if (argc > 3 && pOrderArg < 1) {
        std::cerr << "Invalid polynomial order: " << argv[3] << '\n';
        DebugStop();
    }
    const int internalOrderArg = (argc > 4) ? std::atoi(argv[4]) : -1;
    if (argc > 4 && internalOrderArg < 0) {
        std::cerr << "Invalid internal order: " << argv[4] << '\n';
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
    if (internalOrderArg >= 0) fInputFile["Simulation"]["internalOrder"] = internalOrderArg;
    const int pOrder = fInputFile["Simulation"]["pOrder"];
    const int internalOrder = fInputFile["Simulation"]["internalOrder"];
    if (fInputFile["Simulation"]["ApproximationType"] != 0 && internalOrder < 2) {
        std::cerr << "dynamicsBar2D: the hybrid formulation needs internalOrder >= 2\n";
        DebugStop();
    }

    // With nx given: mesh Bar2D-nx<nx>.msh next to the input's mesh; output names <MeshName>-p<p>i<i>-nx<nx>...
    if (nx > 0) {
        const std::string meshDir = fInputFile["MeshDirectory"];
        const std::string meshFile = meshDir.substr(0, meshDir.find_last_of('/') + 1) + "Bar2D-nx" + std::to_string(nx) + ".msh";
        if (!std::ifstream(meshFile)) {
            std::cerr << "Mesh not found: " << meshFile << '\n';
            DebugStop();
        }
        fInputFile["MeshDirectory"] = meshFile;
        fInputFile["MeshName"] = fInputFile["MeshName"].get<std::string>() + "-p" + std::to_string(pOrder) + "i"
                                 + std::to_string(internalOrder) + "-nx" + std::to_string(nx);
    }
    std::cout << "Input: " << filepath << "\nMesh: " << fInputFile["MeshDirectory"].get<std::string>()
              << "\npOrder: " << pOrder << ", internalOrder: " << internalOrder << "\n";

    // The exact solution below holds for nu = 0 only (traction-free top and bottom edges)
    const REAL young = fInputFile["DomainData"][0]["Young"];
    const REAL density = fInputFile["DomainData"][0]["Density"];
    const REAL poisson = fInputFile["DomainData"][0]["Poisson"];
    if(poisson != 0.){
        std::cerr << "dynamicsBar2D: the exact solution needs \"Poisson\" = 0\n";
        DebugStop();
    }

    DynamicSimulation mySimulation(fInputFile);

//-------------------------------- Meshes and analysis --------------------------------------
    mySimulation.GenerateGeoMesh();
    mySimulation.CreateCompMesh();
    mySimulation.SetAnalysis();

    const REAL timeStep = fInputFile["Simulation"]["TimeStep"];
    const int nSteps = fInputFile["Simulation"]["NumSteps"];
    mySimulation.SetTimeStep(timeStep);
    mySimulation.SetNumSteps(nSteps);

//------------------------------ Initial conditions and exact solution -----------------------
    // First mode with phase phi: u = A sin(kx) cos(wt + phi), so u0 = A sin(kx) cos(phi), v0 = -A w sin(kx) sin(phi),
    // k = pi/(2L), w = c k, c = sqrt(E/rho). u0 and v0 are projected in Initialize() ("InitialConditionFunc" = true).
    const REAL waveSpeed = std::sqrt(young / density);
    const REAL pi = std::acos(-1.);
    modeOmega = waveSpeed * pi / (2. * barLength);
    modePhase = fInputFile["Simulation"].value("ModePhaseDeg", 0.0) * pi / 180.;

    const REAL period = 2. * pi / modeOmega;
    const REAL finalTime = nSteps * timeStep;
    std::cout << "First mode: period T = " << period << ", simulated time = " << finalTime
              << " (" << finalTime / period << " periods, " << period / timeStep << " steps per period)\n";
    if (finalTime < period * (1. - 1.e-12)) {
        std::cout << "WARNING: the simulation is shorter than one period of the first mode\n";
    }

    mySimulation.SetInitialDisplacementFunction(InitialDisplacement);
    mySimulation.SetInitialVelocityFunction(InitialVelocity);

    mySimulation.SetExactSolution([waveSpeed](const TPZVec<REAL> &x, REAL t, TPZVec<STATE> &u, TPZVec<STATE> &v, TPZFMatrix<STATE> &gradU){
        ExactFirstMode(x, t, waveSpeed, u, v, gradU);
    });
    mySimulation.SetExactFaceWork([young](const TPZVec<REAL> &xa, const TPZVec<REAL> &xb, const TPZVec<REAL> &normal,
                                          REAL tn, REAL tn1){
        return ExactFirstModeFaceWork(xa, xb, normal, tn, tn1, young);
    });

    // Condensed hybrid ("Condensed" = true): RK4 on the velocity-stress system, in progress (Formulation-Review.txt).
    // So far: [A B^T; B M] and the mean mass checks (step 3), RK4 matrices (step 4), initial condition (step 5),
    // one RK4 step against its Taylor polynomial (step 6).
    if(mySimulation.IsCondensed()){
        mySimulation.AssembleCondensedMeanSystem();
        mySimulation.CheckMeanMass();
        mySimulation.BuildRK4Matrices();
        mySimulation.CalculateInitialCondition();
        // Exact element means of u0 and v0 on an axis-aligned rectangle [x1, x2] x [y1, y2]: mean of sin(kx) is
        // (cos kx1 - cos kx2) / (k (x2 - x1)); u_y = 0 and the rotation is 0 (int (y - yc) sin(kx) = 0).
        // x1, x2 = average x of the two left / two right corner nodes (Gmsh writes the nodes with ~1e-12 noise).
        auto meanSinKx = [](TPZGeoEl *gel){
            const REAL k = std::acos(-1.) / (2. * barLength);
            std::vector<REAL> xs;
            for(int in = 0; in < gel->NCornerNodes(); in++){
                TPZManVector<REAL, 3> xn(3);
                gel->NodePtr(in)->GetCoordinates(xn);
                xs.push_back(xn[0]);
            }
            if(xs.size() != 4) DebugStop(); // quadrilaterals
            std::sort(xs.begin(), xs.end());
            const REAL x1 = 0.5 * (xs[0] + xs[1]), x2 = 0.5 * (xs[2] + xs[3]);
            return (std::cos(k * x1) - std::cos(k * x2)) / (k * (x2 - x1));
        };
        mySimulation.CheckMeanProjection(
            [&](TPZGeoEl *gel, TPZVec<STATE> &r){ r[0] = modeAmplitude * std::cos(modePhase) * meanSinKx(gel); r[1] = 0.; r[2] = 0.; },
            [&](TPZGeoEl *gel, TPZVec<STATE> &r){ r[0] = -modeAmplitude * modeOmega * std::sin(modePhase) * meanSinKx(gel); r[1] = 0.; r[2] = 0.; });
        mySimulation.CheckRK4Step();
        return 0;
    }

    if (elementEnergyBalance) {
        if (fInputFile["Simulation"]["ApproximationType"] == 1) mySimulation.SetElementEnergyBalance(true);
        else std::cout << "Element energy balance: skipped (needs the hybrid formulation)\n";
    }

    mySimulation.Initialize();
    mySimulation.NewmarkMethod();
}

// First axial mode of the bar fixed at x = 0, at t = 0: u0 = (A sin(pi x / 2L) cos(phi), 0)
void InitialDisplacement(const TPZVec<REAL> &x, TPZVec<STATE> &u0){

    const REAL pi = std::acos(-1.);
    u0.Fill(0.);
    u0[0] = modeAmplitude * std::sin(pi * x[0] / (2. * barLength)) * std::cos(modePhase);
}

// First axial mode at t = 0: v0 = (-A w sin(pi x / 2L) sin(phi), 0)
void InitialVelocity(const TPZVec<REAL> &x, TPZVec<STATE> &v0){

    const REAL pi = std::acos(-1.);
    v0.Fill(0.);
    v0[0] = -modeAmplitude * modeOmega * std::sin(pi * x[0] / (2. * barLength)) * std::sin(modePhase);
}

// Free vibration in the first mode (nu = 0):
// u_x = A sin(kx) cos(wt + phi), u_y = 0, k = pi/(2L), w = c k  (u = 0 at x = 0, traction free elsewhere)
void ExactFirstMode(const TPZVec<REAL> &x, REAL t, REAL waveSpeed, TPZVec<STATE> &u, TPZVec<STATE> &v, TPZFMatrix<STATE> &gradU){

    const REAL pi = std::acos(-1.);
    const REAL k = pi / (2. * barLength);
    const REAL omega = waveSpeed * k;
    u.Fill(0.);
    v.Fill(0.);
    gradU.Zero();
    u[0] = modeAmplitude * std::sin(k * x[0]) * std::cos(omega * t + modePhase);
    v[0] = -modeAmplitude * omega * std::sin(k * x[0]) * std::sin(omega * t + modePhase);
    gradU(0, 0) = modeAmplitude * k * std::cos(k * x[0]) * std::cos(omega * t + modePhase); // du_x/dx; the other entries are 0
}

// Energy entering an element through the straight face [xa, xb] (outward normal of the element) over [tn, tn1], first mode:
// int_tn^tn1 int_F (sigma n).v ds dt with sigma_xx v_x = -(E A^2 k w / 4) sin(2kx) sin(2 theta), theta = w t + phi, the rest 0
// = -n_x (E A^2 k / 8) S_F (cos 2theta_n - cos 2theta_n+1), S_F = int_F sin(2kx) ds = |F| sin(2k x_mid) sin(k dx) / (k dx)
STATE ExactFirstModeFaceWork(const TPZVec<REAL> &xa, const TPZVec<REAL> &xb, const TPZVec<REAL> &normal, REAL tn, REAL tn1,
                             REAL young){

    const REAL pi = std::acos(-1.);
    const REAL k = pi / (2. * barLength);
    const REAL length = std::sqrt((xb[0] - xa[0]) * (xb[0] - xa[0]) + (xb[1] - xa[1]) * (xb[1] - xa[1]));
    const REAL kdx = k * (xb[0] - xa[0]);
    const REAL sinc = std::abs(kdx) < 1.e-8 ? 1. : std::sin(kdx) / kdx;
    const REAL sF = length * std::sin(k * (xa[0] + xb[0])) * sinc;
    const REAL thetaN = modeOmega * tn + modePhase, thetaN1 = modeOmega * tn1 + modePhase;
    return -normal[0] * young * modeAmplitude * modeAmplitude * k / 8. * sF * (std::cos(2. * thetaN) - std::cos(2. * thetaN1));
}
