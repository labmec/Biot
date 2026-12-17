#include "TPZElasticity1D.h"
#include "pzaxestools.h"
#include <cmath>
    
    
TPZElasticity1D::TPZElasticity1D(int id, STATE E, STATE nu, STATE A, STATE fx, STATE fy, STATE pp) : TPZRegisterClassId(&TPZElasticity1D::ClassId), TBase(id), ff(3,0.){
    fE_def = E;
    fnu_def = nu;
    fSection = A;

    ff[0] = fx;
    ff[1] = fy;
    ff[2] = 0.; // Z component of the body force - not used for this class
    fpp = pp;
    
    fPreStressXX = 0.;  //Prestress in the x direction
    fPreStressYY = 0.;  //Prestress in the y direction
    fPreStressXY = 0.;  //Prestress in the z direction
    fPreStressZZ = 0.;  //Prestress in the z direction
}

TPZElasticity1D::TPZElasticity1D(int id) : TPZRegisterClassId(&TPZElasticity1D::ClassId), TBase(id), ff(3,0.){
    fE_def = 0.;
    fnu_def = 0.;
    fSection = 1.;
    fpp = 0.;

    fPreStressXX = 0.;
    fPreStressYY = 0.;
    fPreStressXY = 0.;
    fPreStressZZ = 0.;
}

REAL TPZElasticity1D::AxisToX(const TPZFMatrix<REAL> &axes) const {
    // axes is 1x3: the unit tangent of the element in global coordinates
    constexpr REAL tol = 1.e-10;
    const REAL ax = axes.GetVal(0,0);
    if (std::abs(std::abs(ax) - 1.) > tol) {
        // The bar must lie along the global x axis (u is the x displacement)
        DebugStop();
    }
    return (ax > 0.) ? 1. : -1.;
}

void TPZElasticity1D::SetPreStress(STATE Sigxx, STATE Sigyy, STATE Sigxy, STATE Sigzz){
	fPreStressXX = Sigxx;
	fPreStressYY = Sigyy;
	fPreStressXY = Sigxy;
    fPreStressZZ = Sigzz;
}

int TPZElasticity1D::NStateVariables() const {
	return 1;
}

void TPZElasticity1D::ComputeD(const TPZVec<REAL> &x, TPZFMatrix<STATE> &D){
    
    const REAL E = fE_def;
    const REAL nu = fnu_def;
    const REAL A = fSection;

    const REAL factor = SetConstitutiveLaw(ELongBar); //TODO

    D.Redim(1, 1);
    D.Zero();
    D(0, 0) = factor;
}

void TPZElasticity1D::Contribute(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek, TPZFMatrix<STATE> &ef)
{
	const TPZFMatrix<REAL> &dphi = data.dphix;
	const TPZFMatrix<REAL> &phi = data.fH1.fPhi;
	const TPZFMatrix<REAL> &axes = data.axes;
	
	int64_t phc,phr,dphc,dphr,efr,efc,ekr,ekc;
	phc = phi.Cols();
	phr = phi.Rows();
	dphc = dphi.Cols();
	dphr = dphi.Rows();
	efr = ef.Rows();
	efc = ef.Cols();
	ekr = ek.Rows();
	ekc = ek.Cols();

    TPZFNMatrix<9,STATE> D(1,1);
    ComputeD(data.x, D);

    TPZManVector<STATE,3> floc(ff);
	if(fForcingFunction) {            
		TPZManVector<STATE,3> res(3,0.);
		fForcingFunction(data.x,res);
		floc[0] = res[0];
	}
	
    TPZFNMatrix<60,STATE> BMat(1,phr,0.), DBMat(1,phr);

    // dphi is the derivative along the element axis s; u is the x displacement,
    // so the strain operator is d/dx = (dx/ds) d/ds
    const REAL sx = AxisToX(axes);
    for(int i = 0; i < phr; i++) {
        BMat(0,i) = sx * dphi(0,i);
    }
    D.Multiply(BMat, DBMat);
    ek.AddContribution(0, 0, BMat, 1, DBMat, 0, weight);

    // Initial axial force N0 = sigma_xx * A
    const STATE N0 = fPreStressXX * fSection;
    for( int in = 0; in < phr; in++ ) {
        for (int col = 0; col < efc; col++)
        {
            ef(in, col) += weight * (floc[0]*phi(in,0) - BMat(0,in)*N0);
        }
    }
}

void TPZElasticity1D::ContributeBC(const TPZMaterialDataT<STATE> &data, REAL weight, TPZFMatrix<STATE> &ek,TPZFMatrix<STATE> &ef,TPZBndCondT<STATE> &bc)
{
	const TPZFMatrix<REAL> &phi = data.phi;
    int dim = 1;
	const auto &BIGNUMBER  = TPZMaterial::fBigNumber;
    
	int phr = phi.Rows();
	short in,jn;
    int nstate = NStateVariables();

    const auto nloads = this->fNumLoadCases;
    constexpr int nvars = 1;

    TPZFNMatrix<30,STATE> v1(nvars,nvars);
    v1 = bc.Val1();
    TPZManVector<STATE,10> v2(nvars);
    v2 = bc.Val2();
  
    if(bc.HasForcingFunctionBC() && (bc.Type() == 1)) {
        TPZManVector<STATE> u_ex(1,0.);
        TPZFNMatrix<4,STATE> dsol(1,2,0.);
        bc.ForcingFunctionBC()(data.x, u_ex, dsol);
        TPZFNMatrix<9,STATE> D(1,1);
        ComputeD(data.x, D);
        if (fLoadFunctionBC){
            if(bc.Type() != 1) DebugStop();
            v2 = u_ex; 
        }
        else{
            DebugStop();
        }
    } else if(bc.HasForcingFunctionBC() && bc.Type() == 0) {
        TPZManVector<STATE> u_ex(1,0.);
        TPZFNMatrix<4,STATE> dsol(1,2,0.);
        bc.ForcingFunctionBC()(data.x,u_ex,dsol);
        v2 = u_ex;
    }

    switch (bc.Type()) {
        case 0 :			// Dirichlet condition
        {
            for(in = 0 ; in < phr; in++) {
                ef(in,0) += BIGNUMBER * v2[0] * phi(in,0) * weight;        // forced displacement in x direction
                for (jn = 0 ; jn < phr; jn++)
                {
                    ek(in, jn) += BIGNUMBER * phi(in,0) *phi(jn,0) * weight;
                }
            }
        }
            break;
            
        case 1 :		// Neumann condition
        {
            for (in = 0; in < phr; in++) 
            {
                ef(in,0) += v2[0] * phi(in,0) * weight;        // force in x direction
            }
        }
            break;
    } 
}

void TPZElasticity1D::FillDataRequirements(TPZMaterialData &data) const 
{
    data.fNeedsSol = false;
    data.fNeedsNormal = false;
}

void TPZElasticity1D::FillBoundaryConditionDataRequirements(int type, TPZMaterialData &data) const
{
    data.fNeedsSol = false;
    data.fNeedsNormal = false;
}

void TPZElasticity1D::VariableNames(TPZVec<std::string> &names) const {
    names.Resize(10);
	names[1] = "Displacement";
	names[2] = "SigmaX";
	names[3] = "Strain";
    names[4] = "Stress";
    names[5] = "Young_Modulus";
    names[8] = "SectionArea";
    names[7] = "Poisson";
}

int TPZElasticity1D::VariableIndex(const std::string &name) const
{

	if(!strcmp("Displacement",name.c_str()))     return 1;
	if(!strcmp("SigmaX",name.c_str()))           return 2;
	if(!strcmp("Strain",name.c_str()))           return 3;
	if(!strcmp("Stress",name.c_str()))           return 2;
    if(!strcmp("ErrorEnergy", name.c_str()))    return 100; // column 0 of ElementSolution (after PostProcessError)
    if(!strcmp("ErrorL2", name.c_str()))        return 101; // column 1

    return 0;
}

int TPZElasticity1D::NSolutionVariables(int var) const
{
	switch(var) {
		case 1:
		case 2:
        case 3:
			return 1;
        case 100: // ErrorEnergy
        case 101: // ErrorL2
            return 1;
		default:
			return TPZMaterial::NSolutionVariables(var);
	}  
}

void TPZElasticity1D::Solution(const TPZMaterialDataT<STATE> &data, int var, TPZVec<STATE> &Solout){

    const TPZVec<STATE> &Sol = data.sol[0];
    const TPZFMatrix<STATE> &DSol = data.dsol[0];
    const TPZFMatrix<REAL> &axes = data.axes;

    // Same convention as Contribute: du/dx = (dx/ds) du/ds
    REAL StrainX = AxisToX(axes) * DSol(0,0); // du/dx
    REAL SigmaX = fE_def * StrainX;

    if(var == 1)
    {
        Solout[0] = Sol[0];
        return;
    }
    if(var == 2)
    {
        Solout[0] = SigmaX;
        return;
    }
    if(var == 3)
    {
        Solout[0] = StrainX;
        return;
    }
}

int TPZElasticity1D::ClassId() const
{
    return Hash("TPZElasticity1D") ^ TBase::ClassId() << 1;
}

void TPZElasticity1D::Read(TPZStream &buf, void *context)
{
    TBase::Read(buf,context);
	buf.Read(&fE_def,1);
	buf.Read(&fnu_def,1);
    buf.Read(&fSection,1);
	buf.Read(&fPreStressXX,1);
	buf.Read(&fPreStressYY,1);
	buf.Read(&fPreStressXY,1);
	buf.Read(&fPreStressZZ,1);
	
	buf.Read(&ff[0],3);
    buf.Read(&fPostProcIndex);
	
}
	
void TPZElasticity1D::Write(TPZStream &buf, int withclassid) const
{
    TBase::Write(buf,withclassid);
	buf.Write(&fE_def,1);
	buf.Write(&fnu_def,1);
    buf.Write(&fSection,1);
	buf.Write(&fPreStressXX,1);
	buf.Write(&fPreStressYY,1);
	buf.Write(&fPreStressXY,1);
	buf.Write(&fPreStressZZ,1);
	
	buf.Write(&ff[0],3);
    buf.Write(&fPostProcIndex);
}

// Squared error densities at one point (NeoPZ takes the square root per element and over the mesh):
//  values[0] = EA (du/dx - du_h/dx)^2  (energy norm, no 1/2)
//  values[1] = (u - u_h)^2              (L2 norm)
// The exact solution gives u in result[0] and du/dx in gradient(0,0).
void TPZElasticity1D::Errors(const TPZMaterialDataT<STATE> &data, TPZVec<REAL> &values) {

    if(!this->HasExactSol()){
        PZError << __PRETTY_FUNCTION__ << ": the material has no exact solution (SetExactSol)\n";
        DebugStop();
    }
    values.Resize(NEvalErrors());
    values.Fill(0.);

    TPZManVector<STATE,3> uExact(3, 0.);
    TPZFNMatrix<9,STATE> duExact(3, 3, 0.);
    this->ExactSol()(data.x, uExact, duExact);

    // Same convention as Contribute and Solution: du/dx = (dx/ds) du/ds
    const STATE duhdx = AxisToX(data.axes) * data.dsol[0].GetVal(0,0);
    const STATE strainError = duExact(0,0) - duhdx;
    const STATE dispError = uExact[0] - data.sol[0][0];

    TPZFNMatrix<1,STATE> D(1, 1, 0.);
    ComputeD(data.x, D);

    values[0] = D(0,0) * strainError * strainError;
    values[1] = dispError * dispError;
}
