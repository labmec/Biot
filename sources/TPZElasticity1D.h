#ifndef TPZELASTICITY1D_H
#define TPZELASTICITY1D_H

#include "TPZMatBase.h"
#include "TPZMatSingleSpace.h"
#include "TPZMatErrorSingleSpace.h"
#include "TPZMatLoadCases.h"

class TPZElasticity1D : public TPZMatBase<STATE,
                                          TPZMatSingleSpaceT<STATE>,
                                          TPZMatErrorSingleSpace<STATE>,
                                          TPZMatLoadCases<STATE>>
{
public:
    using TBase = TPZMatBase<STATE,
                             TPZMatSingleSpaceT<STATE>,
                             TPZMatErrorSingleSpace<STATE>,
                             TPZMatLoadCases<STATE>>;
    enum EConstitutive {ELongBar, ESpring};
public :
    
	/** 
	 * @brief Creates an elastic material with:
	 * @param id material id
	 * @param E elasticity modulus
	 * @param nu poisson coefficient
	 * @param fx forcing function \f$ -x = fx \f$ 
	 * @param fy forcing function \f$ -y = fy \f$
	 * @param plainstress \f$ plainstress = 1 \f$ indicates use of plainstress
	 */
	TPZElasticity1D(int id, STATE E, STATE nu, STATE A, STATE fx, STATE fy, STATE pp);
    
    TPZElasticity1D(int id);

    /** @name Elasticity */
    /** @brief Set elasticity parameters */
    void SetElasticity(STATE E, STATE nu, STATE A)
    {
        fE_def	= E;  // Young modulus
        fnu_def	= nu;   // poisson coefficient
        fSection = A;
    }

    REAL SetConstitutiveLaw(EConstitutive constitutive) const
    {
        switch (constitutive)
        {
        case ELongBar:
            return fE_def * fSection;
        case ESpring:
            DebugStop(); // TODO: spring constitutive law not implemented
            return 0.;
        default:
            DebugStop();
            return 0.;
        }
    }

    void ComputeD(const TPZVec<REAL> &x, TPZFMatrix<STATE> &D);
    
    /** @brief Set forcing function */
    void SetBodyForce(STATE fx, STATE pp)
    {
        ff[0] = fx;
        fpp = pp;
    }
    

/** @brief Returns the elasticity modulus E */
	STATE E() {
        return fE_def;
    }
	
	/** @brief Returns the poison coefficient modulus E */
	STATE Nu() {
        return fnu_def;
    }
	
	/** @brief Set PresStress Tensor */
	void SetPreStress(STATE Sigxx, STATE Sigyy, STATE Sigxy, STATE Sigzz);
       /**@}*/
    
    /** @brief Returns the pre-stress components {XX, YY, XY, ZZ} (same order as SetPreStress) */
    TPZManVector<STATE,4> GetPreStress() const {
        TPZManVector<STATE,4> PreStress(4,0.);
        PreStress[0] = fPreStressXX;
        PreStress[1] = fPreStressYY;
        PreStress[2] = fPreStressXY;
        PreStress[3] = fPreStressZZ;
        return PreStress;
    }

    void SetLoadFunctionBC(){
        fLoadFunctionBC = true;
    }

	/** @brief Returns the model dimension */
	int Dimension() const  override { return 1;}
	
	/** @brief Returns the number of state variables associated with the material */
	 int NStateVariables() const override;
	
	/** @brief Returns the material name*/
	std::string Name()  const override { return "TPZElasticity1D"; }
	
	/** @brief Calculates the element stiffness matrix */
	void Contribute(const TPZMaterialDataT<STATE> &data, STATE weight,
                    TPZFMatrix<STATE> &ek,TPZFMatrix<STATE> &ef) override;

    /** @brief Applies the element boundary conditions */
	void ContributeBC(const TPZMaterialDataT<STATE> &data,STATE weight,
                      TPZFMatrix<STATE> &ek,TPZFMatrix<STATE> &ef,
                      TPZBndCondT<STATE> &bc) override;

    void FillDataRequirements(TPZMaterialData &data) const override;

    void FillBoundaryConditionDataRequirements(int type, TPZMaterialData &data) const override;

    /// @brief returns the variable names associated with the material
    void VariableNames(TPZVec<std::string> &names) const;

	/** @brief Returns the variable index associated with the name */
	int VariableIndex(const std::string &name) const override;
	
	/** 
	 * @brief Returns the number of variables associated with the variable indexed by var.
	 */
	int NSolutionVariables(int var) const override;

    /** @brief Returns the solution associated with the var index based on the finite element approximation */
    void Solution(const TPZMaterialDataT<STATE> &data, int var,
                  TPZVec<STATE> &Solout) override;
    
	/** @} */

    /** @name Errors */
	/** @{ */
    /** @brief Returns the number of norm errors. Default is 3: energy, L2 and H1. */
    int NEvalErrors() const override {return 2;}
    
    void ErrorNames(TPZVec<std::string> &errornames) const override {
        errornames.resize(NEvalErrors());
        errornames = {"Energy","L2"};
    }


    void GetSolDimensions(uint64_t &u_len, uint64_t &du_row, uint64_t &du_col) const override
    {
        u_len=1;
        du_row=1;
        du_col=1;
    };

    int ClassId() const override;

	void Read(TPZStream &buf, void *context) override;
	
	void Write(TPZStream &buf, int withclassid) const override;
     
protected:

	void Errors(const TPZMaterialDataT<STATE> &data, TPZVec<STATE> &values) override;

    /**
     * @brief Returns d(x)/d(s), the x component of the element axis (+1 or -1).
     * The scalar unknown u is the displacement along the global x direction, so
     * du/dx = AxisToX(axes) * du/ds. Calls DebugStop() if the element is not
     * aligned with the x axis.
     */
    REAL AxisToX(const TPZFMatrix<REAL> &axes) const;

	/** @brief Elasticity modulus */
	STATE fE_def = 1.0;
	
	/** @brief Poison coeficient */
	STATE fnu_def = 0.0;

	/** @brief Cross-Section Area */
	STATE fSection = 1.0;

	/** @brief Forcing vector */
	TPZManVector<STATE,3> ff;

	/** @brief Pore pressure */
	STATE fpp;
	
	/** @brief Pre Stress Tensor - Sigma XX */
	STATE fPreStressXX;
	
	/** @brief Pre Stress Tensor - Sigma YY */
	STATE fPreStressYY;
	
	/** @brief Pre Stress Tensor - Sigma XY */
	STATE fPreStressXY;
    
    /** @brief Pre Stress Tensor - Sigma ZZ */
    STATE fPreStressZZ;

    /** @brief Applied load function load as BC */
	bool fLoadFunctionBC = false;

};

#endif
