#ifndef SOURCES_H
#define SOURCES_H

#include <string>
#include <iostream>
#include "pzlog.h"
#include <Elasticity/TPZElasticity2D.h>
#include <Elasticity/TPZElasticity3D.h>
#include <Elasticity/TPZHybridElasticity2D.h>
#include <Elasticity/TPZHybridElasticity3D.h>
#include "TPZDynamicHybridElasticity2D.h"
#include <TPZLinearAnalysis.h>
#include "TPZSSpStructMatrix.h"
#include "pzstepsolver.h"
#include "TPZMultiphysicsCompMesh.h"
#include "TPZApproxCreator.h"
#include "TPZH1ApproxCreator.h"
#include "TPZNullMaterialCS.h"
#include "TPZNullMaterialSol.h"
#include "TPZSlipMaterial.h"
#include "TPZSimpleTimer.h"
#include "pzbuildmultiphysicsmesh.h"
#include "TPZVTKGenerator.h"
#include "TPZStructMatrixOMPorTBB.h"
#include "pzskylstrmatrix.h"
#include "TPZVTKGeoMesh.h"
#include "TPZGmshReader.h"
#include "TPZExtendGridDimension.h"
#include "pzintel.h"
#include "pzcondensedcompel.h"
#include <json.hpp>
using json = nlohmann::json;

#include "TPZRefPatternDataBase.h"
#include "TPZRefPatternTools.h"

enum MatID{
    EMatId = 1,
    EFarFieldId = 2,
    EReservoirId = 3,
    EbcLeft = 4,
    EbcRight = 5,
    EbcTop = 6,
    EbcBottom = 7,
    EbcReservoir = 8,
    EFault = 9,
    EFracEnds = 10,
    ELagrange = 500,
    ELayer = 100
};

// 1. Logging
void InitializeLogging(const json &inputFile);

// 2. Geometric mesh
TPZGeoMesh* GenerateGeoMesh(std::string filename, json inputFile, std::set<int> &matIDvolEls, std::set<int> &matIDBCs, std::string meshName = "GeoMesh");

// 3. Initial (geostatic) state
struct InSituState {
    REAL bulkUnitWeight = 0.;
    REAL topLevel = 0.;
    REAL topLoad = 0.;
    REAL K0 = 1.;
    REAL tectonic[2] = {0., 0.};
    REAL fluidGradient = 0.;
    REAL referenceLevel = 0.;
    REAL referencePressure = 0.;
    REAL biot = 1.;
    bool active = false;
    std::map<int, REAL> overpressure;
    std::map<int, REAL> pressureStep;
};

InSituState ReadInSituState(const json &inputFile);
REAL InitialPorePressure(const InSituState &state, REAL y, REAL overpressure);
void InitialStress(const InSituState &state, REAL y, REAL overpressure, TPZVec<STATE> &stress0);
REAL CheckInSituInterfaces(TPZGeoMesh *gmesh, const InSituState &state, REAL tol = 1.e-12);

// 4. Boundary-condition functions
std::function<void (const TPZVec<REAL> &loc, TPZVec<REAL> &rhsVal, TPZFMatrix<REAL> &matVal)> inSituStressBC(int bcId);

// 5. Computational mesh
TPZCompMesh *CreateCompMesh(TPZGeoMesh* gmesh, json inputFile, std::set<int> &matIDpostProcess);

// 6. Analysis
void SetAnalysis(TPZLinearAnalysis* an, TPZCompMesh* cmesh);

// 7. Load steps
void ApplyPreStress(TPZCompMesh* cmesh, json inputFile, int step);

// 8. Fault activation and sliding law
int64_t ApplyFaultCohesion(TPZCompMesh* cmesh, int step);
int64_t ActivateFailedFaultElements(TPZCompMesh* cmesh, int step, int pass);

// 9. Fault kinematics and energy; the solve at one load
void SolveFaultProblem(TPZLinearAnalysis* an, TPZCompMesh* cmesh, int step, std::ostream &faultEnergy);

// 10. Post-processing
void GetCompEls(TPZGeoMesh* gmesh, TPZCompMesh *cmeshHyb, TPZStack<TPZCompEl*> &celVecHyb, std::set<int> &matIds);
TPZVec<REAL> ComputeError(TPZVec<TPZCompEl*> &celVecHyb, TPZFMatrix<STATE> &elSolMat);
TPZVec<REAL> CalcElementEnergy(TPZCompEl* celHyb);
void LinePlot(TPZGeoMesh *gmesh, TPZCompMesh* cmesh, std::set<int> lineMatId, std::set<int> &matIDvolEls, std::map<REAL, TPZVec<REAL>> &results);
void PrintGeoMesh(TPZGeoMesh *gmesh);
void PrintCompMesh(TPZCompMesh *cmesh);

// 11. Unused (3D)
TPZGeoMesh* ExtrudeMesh(TPZGeoMesh* finegmesh, REAL thickness, int numLayers, std::set<int> &matIdBCs, std::string meshName = "GeoMesh3D");
TPZCompMesh *CreateCompMesh3D(TPZGeoMesh* gmesh, json inputFile, int HybridType, std::set<int> &matIDpostProcess);

#endif
