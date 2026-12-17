#include "sources.h"

void PrimalElasticity2D(int refLevel, const std::string &inputPath, std::ofstream &outfileEnergy, std::ofstream &outfilePostProc) {

#ifdef PZ_LOG
    TPZLogger::InitializePZLOG();
#endif

    std::ifstream filejson(inputPath);
    if (!filejson) {
        std::cerr << "Main: cannot open the input file " << inputPath << std::endl;
        DebugStop();
    }
    std::ifstream filejson3d("/home/marina/programming/Biot-Research/Biot/Inputs/Ex5-3d.json");

    json fInputFile = json::parse(filejson,nullptr,true,true,true); 

    //---------------------------- Reading input file ---------------------------------------
    std::string fMeshName = fInputFile["MeshName"];
    std::string fSigTSigN = "LagrangePostProc";
    std::string fMeshDirectory = fInputFile["MeshDirectory"];
    int fHybridType = fInputFile["Simulation"]["ApproximationType"];
    int fNSteps = fInputFile["Simulation"]["Steps"];
    int refUniform = refLevel;
    int refDir = refLevel;
    std::set<int> matIDBCs;
    std::set<int> matIDvolEls;
    std::set<int> matIDpostProcess;

    //---------------------------- Geometric Mesh -------------------------------------------
    TPZGeoMesh *gmesh = GenerateGeoMesh(fMeshDirectory, fInputFile, matIDvolEls, matIDBCs);
    {
        TPZCheckGeom check(gmesh);
        check.UniformRefine(refUniform);
    }
    PrintGeoMesh(gmesh);

    //TPZGeoMesh *gmesh3D = ExtrudeMesh(gmesh, 20.0, 5, matIDBCs);

    //PrintGeoMesh(gmesh3D);

    //---------------------------- Computational Mesh ---------------------------------------
    //TPZCompMesh *cmesh = CreateCompMesh(gmesh, fInputFile, 0, matIDpostProcess);
    TPZCompMesh *cmesh_mult = CreateCompMesh(gmesh, fInputFile, matIDpostProcess);
    //fInputFile = json::parse(filejson3d,nullptr,true,true,true); 
    //TPZCompMesh *cmesh_mult = CreateCompMesh3D(gmesh3D, fInputFile, 1, matIDpostProcess);
    PrintCompMesh(cmesh_mult);

    //--------------------------------- Analysis  --------------------------------------------
    //TPZLinearAnalysis *AnH1 = new TPZLinearAnalysis(cmesh);
    TPZLinearAnalysis *AnHyb = new TPZLinearAnalysis(cmesh_mult, RenumType::ENone);
    PrintCompMesh(cmesh_mult);

    //SetAnalysis(AnH1, cmesh);
    std::ofstream fileFaultEnergy(fMeshName + "_FaultEnergy.txt", std::ios::out);
    SolveFaultProblem(AnHyb, cmesh_mult, 0, fileFaultEnergy);

    //--------------------------------- Post-Process / Error Estimation  --------------------------------------------
    std::map<REAL, TPZVec<REAL>> postProcSol;

    //PrintCompMesh(cmesh);    
    PrintCompMesh(cmesh_mult);
    //PrintGeoMesh(gmesh);
    //PrintGeoMesh(gmesh3D);

    std::set<int> line = {202};

    for(int step = 0; step < fNSteps; step++){
        {
            const std::string plotfile = fMeshName + "_Hybrid";
            constexpr int vtkRes{3};
            TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "PorePressure", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
            auto vtk = TPZVTKGenerator(cmesh_mult, fields, plotfile, vtkRes);
            vtk.SetStep(step);
            vtk.Do();
        }
        {
            const std::string plotfile = fSigTSigN;
            constexpr int vtkRes{3};
            TPZManVector<std::string, 10> fields = {"SigN", "SigT", "SigT_SigN", "SlipTendency", "SigNEff", "CFF", "Sliding", "SlipT", "SlipN"};
            auto vtk = TPZVTKGenerator(cmesh_mult, matIDpostProcess, fields, plotfile, vtkRes);
            vtk.SetStep(step);
            vtk.Do();
        }

        int64_t nelsHyb = cmesh_mult->NElements();
        TPZStack<TPZCompEl*> celHyb(nelsHyb, nullptr);
        TPZSolutionMatrix &solMat = cmesh_mult->ElementSolution();
        solMat.Redim(nelsHyb,1);
        GetCompEls(gmesh, cmesh_mult, celHyb, matIDvolEls);
        TPZVec<STATE> energy = ComputeError(celHyb, solMat);
        // outfileEnergy << cmesh_mult->NEquations() << "\t" << energy[0] << "\t" << energy[1] << std::endl;
        outfileEnergy << step << "\t" << energy[1] << std::endl;

        LinePlot(gmesh, cmesh_mult, matIDpostProcess, matIDvolEls, postProcSol);
        //FailureSearch(gmesh, cmesh_mult, matIDpostProcess, matIDvolEls, postProcSol);
        outfilePostProc << "{";
        for(auto& sol : postProcSol){
            outfilePostProc << "{" << sol.first << "," << sol.second << "},\n";
        }
        outfilePostProc << "}";

        ApplyPreStress(cmesh_mult, fInputFile, step+1);
        SolveFaultProblem(AnHyb, cmesh_mult, step+1, fileFaultEnergy);
    }

    int64_t nelsHyb = cmesh_mult->NElements();
    TPZStack<TPZCompEl*> celHyb(nelsHyb, nullptr);
    TPZSolutionMatrix &solMat = cmesh_mult->ElementSolution();
    solMat.Redim(nelsHyb,1);
    GetCompEls(gmesh, cmesh_mult, celHyb, matIDvolEls);
    TPZVec<STATE> energy = ComputeError(celHyb, solMat);
    // outfileEnergy << cmesh_mult->NEquations() << "\t" << energy[0] << "\t" << energy[1] << std::endl;
    outfileEnergy << fNSteps << "\t" << energy[1] << std::endl;

    {
        const std::string plotfile = fMeshName + "_Hybrid";
        constexpr int vtkRes{3};
        TPZManVector<std::string, 10> fields = {"Displacement", "Strain", "PorePressure", "SigmaX", "SigmaY", "StressEffecY", "StressEffecX"};
        auto vtk = TPZVTKGenerator(cmesh_mult, fields, plotfile, vtkRes);
        vtk.SetStep(fNSteps);
        vtk.Do();
    }
    {
        const std::string plotfile = fSigTSigN;
        constexpr int vtkRes{2};
        TPZManVector<std::string, 10> fields = {"SigN", "SigT", "SigT_SigN", "SlipTendency", "SigNEff", "CFF", "Sliding", "SlipT", "SlipN"};
        auto vtk = TPZVTKGenerator(cmesh_mult, matIDpostProcess, fields, plotfile, vtkRes);
        vtk.SetStep(fNSteps);
        vtk.Do();
    }

    PrintCompMesh(cmesh_mult);
    PrintGeoMesh(gmesh);

}


// Main [input.json]: static fault problem; default input Inputs/Test-FaultEmbedded.json
int main(int argc, char **argv) {

    const std::string inputPath = (argc > 1) ? argv[1]
        : "/home/marina/programming/Biot-Research/Biot/Inputs/Test-FaultEmbedded.json";

#ifdef PZ_LOG
    TPZLogger::InitializePZLOG();
#endif

    gRefDBase.InitializeRefPatterns(2);
    
    std::ofstream fileEnergy("energy.txt", std::ios::out);
    std::ofstream filePostProc("linePostProc.txt", std::ios::out);
    fileEnergy << "Step\t" << "Energy" << std::endl;
    filePostProc << "Fault State" << std::endl;
    int refMax = 0;
    for(int ref = 0; ref <= refMax; ref++)
        PrimalElasticity2D(ref, inputPath, fileEnergy, filePostProc);
    return 0;
}