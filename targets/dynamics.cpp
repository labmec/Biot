#include "DynamicProblem.h"
#include "sources.h"

//TODO NEXT STEPS
//TODO Clean up code
//TODO Build work flow, what is needed to run a simulation, features and limitations
//TODO Implement modal analysis here
//TODO Performe free dynamic response test (structure that is loaded and then released)
//TODO Energy computation 
//TODO Check stability, energy, equilibrium, constraint satisfied 
//TODO Perfome memories checks. How to do it for specific operations?
//TODO Add damping
//TODO Tests with fault release
//TODO Check if the current implementation holds for fault 
//TODO How to couple quasi-static to dynamic?

void myLoadFunc(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void ReleaseLoad(const TPZVec<REAL> &x, STATE time, TPZVec<STATE> &res);
void myLoadFuncBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);
void ReleaseLoadBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal);
void initialDispFunc(TPZCompMesh* cmesh, TPZFMatrix<STATE> &res);
void PermuteSystem(TPZCompMesh* cmesh);

int main(int argc, char* argv[]) {

#ifdef PZ_LOG
    TPZLogger::InitializePZLOG();
#endif

//------------------------------ Reading input file ---------------------------------------
    // Usage: Dynamics <input.json> (required)
    if (argc < 2) {
        std::cerr << "Usage: Dynamics <input.json>\n";
        return 1;
    }
    std::string filepath = argv[1];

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
    //mySimulation.SetLoadFunctionBC(myLoadFuncBC);
    TPZCompMesh *cmesh_mult = mySimulation.CreateCompMesh();
    PrintCompMesh(cmesh_mult);

//------------------------------------- Analysis --------------------------------------------
    TPZLinearAnalysis *AnHyb = mySimulation.SetAnalysis();
    PrintCompMesh(cmesh_mult);
    PrintGeoMesh(gmesh);

    REAL fTimeStep = fInputFile["Simulation"]["TimeStep"];
    REAL fNSteps = fInputFile["Simulation"]["NumSteps"];
    mySimulation.SetTimeStep(fTimeStep); 
    mySimulation.SetNumSteps(fNSteps);
    //PermuteSystem(cmesh_mult); //! Works only with Rigid-Body Space
    mySimulation.SolveStaticProblem();

    // Condensed system: no permutation and no second analysis (the steps below are for the full system)
    if(mySimulation.IsCondensed()){
        // U0 (with the physical lambda0), V0, A0 and the factored effective system K + c0 M
        mySimulation.Initialize();
        mySimulation.NewmarkMethod();
        return 0;
    }

    PermuteSystem(cmesh_mult); //! See if this is necessary still
    // The mesh now contains the static state in the new ordering.
    TPZFMatrix<STATE> permutedStaticSolution = cmesh_mult->Solution();
    TPZLinearAnalysis *AnHyb2 = mySimulation.SetAnalysis();
    // Initialize both the new analysis and its mesh from that state.
    AnHyb2->LoadSolution(permutedStaticSolution);

    //mySimulation.SetLoadFunction(ReleaseLoad);  // Release load 
    //mySimulation.SetLoadFunctionBC(ReleaseLoadBC); 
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
    rhsVal[0] = 0.0;
    rhsVal[1] = -amplitude; // * std::cos(omega * time);
};

void ReleaseLoadBC(const TPZVec<REAL> &loc, STATE time, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal){ 

    matVal.Zero();
    rhsVal.Fill(0.);
};

void initialDispFunc(TPZCompMesh* cmesh, TPZFMatrix<STATE> &res){ //TODO CHECK

    const REAL amplitude = 0.01; //m
    const REAL length = 1.0; //m
    const REAL pi = std::acos(-1.);
    const REAL omega = pi / (2 * length);

    auto u0 = [=](REAL x) {
        return amplitude * std::sin(pi*x/(2.0*length));
    };

    res.Redim(cmesh->Solution().Rows(), 1);
    res.Zero();

    for (TPZCompEl *compEl : cmesh->ElementVec()) {

        if (!compEl || compEl->Dimension() != 1) continue;

        auto *el = dynamic_cast<TPZInterpolationSpace *>(compEl);
        if (!el) DebugStop();

        const int n = el->NShapeF();

        TPZFMatrix<STATE> Phis(n, n, 0.0);
        TPZFMatrix<STATE> values(n, 1, 0.0);

        TPZFMatrix<REAL> phi, dphi;
        TPZManVector<REAL, 3> qsi(1, 0.0);
        TPZManVector<REAL, 3> x(3, 0.0);

        for (int k = 0; k < n; k++) {
            qsi[0] = -std::cos(pi*k/(n - 1)); // Chebyshev–Lobatto points

            el->Reference()->X(qsi, x);  // Reference point -> physical point
            el->Shape(qsi, phi, dphi);   // Evaluate every shape function

            values(k, 0) = u0(x[0]);

            for (int j = 0; j < n; j++) {
                Phis(k, j) = phi(j, 0);
            }
        }

        TPZFMatrix<STATE> coeffs = values;
        Phis.SolveDirect(coeffs, ELU); // Solving U0 = coeffs Phi

        // mapping element-local coefficients through its connects
        int localShape = 0;

        for (int ic = 0; ic < el->NConnects(); ic++) {
            const TPZConnect &connect = el->Connect(ic);

            if (connect.NShape() == 0) continue;

            int nshape = connect.NShape();

            // Preconditions for this scalar, uncondensed H1 example.
            if (connect.IsCondensed() || connect.SequenceNumber() < 0|| connect.HasDependency()) DebugStop();

            const int64_t firstEq = cmesh->Block().Position(connect.SequenceNumber());

            int64_t blockSize = cmesh->Block().Size(connect.SequenceNumber());


            for (int j = firstEq; j < firstEq + connect.NShape(); j++) {
                res(j, 0) = coeffs(localShape, 0);
                localShape++;
            }

        }
    }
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

