/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
	\\  /    A nd           | www.openfoam.com
	 \\/     M anipulation  |
-------------------------------------------------------------------------------
	Copyright (C) 2012-2017 OpenFOAM Foundation
	Copyright (C) 2021 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
	This file is part of OpenFOAM.

	OpenFOAM is free software: you can redistribute it and/or modify it
	under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
	ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
	FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
	for more details.

	You should have received a copy of the GNU General Public License
	along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "wakeCalibrator.H"
#include "fvMesh.H"
#include "Time.H"
#include "fvCFD.H"
//#include "IFstream.H"
//#include "syncTools.H"
//#include "unitConversion.H"
#include <math.h>
#include <vector>
#include <cfloat>
// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::fv::wakeCalibrator::wakeCalibrator(const dictionary &dict)
{
	bCalib_ = dict.lookupOrDefault(
		"wakeCalib",
		false);

	propD_ = dict.get<scalar>("diameterRef");
	URef_ = dict.get<scalar>("URef");

	// Check applicable condition
	bool bCorrectByOpenWater = dict.lookupOrDefault(
		"correctByOpenWaterData",
		false);
	bool bSixDoF = dict.lookupOrDefault(
		"sixDOFSolverCoupling",
		false);
	bool bPropellerControl = dict.lookupOrDefault(
		"propellerControl",
		false);
	bool bCorrectUAtDisk = dict.lookupOrDefault(
		"correctUAtDisk",
		false);

	if (bCalib_)
	{
		// Output information
		Info<< endl
			<< "    Wake calibrator is activated." << endl;

		if (!bCorrectByOpenWater)
		{
			FatalErrorIn("Foam::fv::wakeCalibrator::wakeCalibrator(const dictionary &dict, const fvMesh &mesh)") 
				<< "correctByOpenWaterData is turned OFF, please turn ON to apply Calibrator" << nl
				<< exit(FatalError);
		}

		if (bSixDoF)
		{
			FatalErrorIn("Foam::fv::wakeCalibrator::wakeCalibrator(const dictionary &dict, const fvMesh &mesh)") 
				<< "sixDOFSolverCoupling is turned ON, please turn OFF to apply Calibrator" << nl
				<< exit(FatalError);
		}

		if (bPropellerControl)
		{
			FatalErrorIn("Foam::fv::wakeCalibrator::wakeCalibrator(const dictionary &dict, const fvMesh &mesh)") 
				<< "propellerControl is turned ON, please turn OFF to apply Calibrator" << nl
				<< exit(FatalError);
		}

		if (!bCorrectUAtDisk)
		{
			FatalErrorIn("Foam::fv::wakeCalibrator::wakeCalibrator(const dictionary &dict, const fvMesh &mesh)") 
				<< "correctUAtDisk is turned OFF, please turn ON to apply Calibrator" << nl
				<< exit(FatalError);
		}

		// If all conditions are passed, read dict
		const dictionary &wakeCalibDict(
			dict.subDict("wakeCalibSettings"));

		wakeCalibDict.lookup("tolerance") >> tol_;
		wakeCalibDict.lookup("expectWake") >> expectWake_;
		wakeCalibDict.lookup("wakeTolerance") >> wakeTol_;
		wakeCalibDict.lookup("iniW1") >> iniW1_;
		wakeCalibDict.lookup("iniW2") >> iniW2_;
		wakeCalibDict.lookup("pTolerance") >> pTol_;
		//expectWake_ = wakeCalibDict.get<scalar>("expectWake");

		// Read Open water data
		const dictionary& openWaterDict
        (
            dict.subDict("openWaterCorrection")
        );
        
        List<List<scalar>> expData = openWaterDict.lookup("openWaterData");
        const label nExp = expData.size();

        //Extract scale tables from inputted list
        jList_.resize(nExp, 0);
		nList_.resize(nExp, 0);

        for (label j=0; j<nExp; j++)
        {
            jList_[j] = expData[j][0];
			nList_[j] = 0.1047198*URef_*60/(jList_[j]*propD_); // convert from rpm to rad/s
        }

		// Pointer to the running case, case 0 will be ran firstly
		ptr_ = 0;

		// Convergence flag
		w1Converged_ = false;
		w2Converged_ = false;

		// Running flag
		runW2_ = false;

		// Initial value
		wake1_ = -0.1;
		wake2_ = 0.1;
		w1_ = iniW1_;
		w2_ = iniW2_;
		
		UwList_.resize(nExp, 0);

		wakeCalibDict.readEntry("U", UName_);
		wakeCalibDict.readEntry("p", pName_);
		wakeCalibDict.readEntry("UInit", UInit_);
		wakeCalibDict.readEntry("pInit", pInit_);

		finishRunning_ = false;
	}
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
Foam::scalar Foam::fv::wakeCalibrator::setPropSpeed() const
{
	return nList_[ptr_];
}

bool Foam::fv::wakeCalibrator::active() const
{ 
	return bCalib_;
}

void Foam::fv::wakeCalibrator::setUWeight(List<scalar> &weightUCorr, scalar coeff)
{
	// Set value to 1st element, the other elements are 0
	weightUCorr[weightUCorr.size()-1] = coeff;
	for (label i=0; i<weightUCorr.size()-1; i++)
	{
		weightUCorr[i] = 0;
	}
}

Foam::scalar Foam::fv::wakeCalibrator::doCalib
(
	const fvMesh &mesh,
	List<scalar> &weightUCorr,
	scalar wake
)
{
	if (ptr_ < nList_.size() && !finishRunning_)
	{
		// w1 w2 w3 are Uweights
		// f(w) must return a respectively wake factor

		Info<< "Open Water Calibrator output:" << nl;

		if (fabs((w2_ - w1_)/w2_) > tol_)
		{
			Info<< "    Status: running at J            = " << jList_[ptr_] << nl
			    << "    Current wake factor             = " << wake << nl
				<< "    Uw1, Uw2                        = " << w1_ << ", " << w2_ << nl
            	<< "    Weight Error                    = " << fabs(w2_ - w1_)/w2_ << nl;

			// Calculate wake factor at weights w1_ and w3_
			bool wakeConverge = calcWake(mesh,weightUCorr,wake);

			if (wakeConverge)
			{
				Info<< "    Wake fractions at Uw1, Uw2 are CONVERGED " << nl
            		<< "    W1, W2                          = " << wake1_ << ", " << wake2_ << nl;

				scalar w3 = linearInterpolateUw();

				if (fabs(w1_-w3)<=fabs(w2_-w3))
				{
					w2_ = w3;
				}
				else
				{
					w1_ = w3;
				}
			}
			else
			{
				Info<< "    Wake fractions at Uw1, Uw2 are NOT CONVERGED " << nl;
			}
		}
		else
		{
			Info<< "    Status: J = " << jList_[ptr_] << " is CONVERGED" << nl
				<< "    Converged UWeight               = " << w1_ << endl;
			UwList_[ptr_] = w1_;
			//if (ptr_ < nList_.size()-1)
			ptr_ ++; //increase pointer
			
			// Reset variables
			wake1_ = -0.1;
			wake2_ = 0.1;
			w1_ = iniW1_;
			w2_ = iniW2_;
		}
	}
	else
	{
		// Find polynomial
		int polyOrder(evaluateOrder(jList_,UwList_));
		std::vector<scalar> polyWeights = generatePolynomialEquation(jList_, UwList_, polyOrder);

		Info << "    Polynomial equation weights     = " << polyWeights << nl
		     << "    U weights list                  = " << UwList_ << endl;
		finishRunning_ = true;
		// ptr_--;

		// Stop case and write results
		const Foam::Time& currentTime = mesh.time();
		const_cast<Foam::Time&>(currentTime).writeAndEnd();
	}

	if (ptr_ < nList_.size())
		return nList_[ptr_];
	else
		return nList_[0];
}

bool Foam::fv::wakeCalibrator::calcWake
(
	const fvMesh &mesh,
	List<scalar> &weightUCorr,
	scalar wake
)
{
	bool pressureConverged = false;
	const Foam::dictionary& solverDict = mesh.data().solverPerformanceDict();
	if (solverDict.found(pName_))
	{
		const List<SolverPerformance<scalar>> sp
		(
			solverDict.lookup(pName_)
		);

		const SolverPerformance<scalar>& sp0 = sp.first();
		//const word& solverName = sp0.solverName();
		const scalar& initialResidual = sp0.initialResidual();
		//const Type& finalResidual = sp0.finalResidual();
		//const labelType nIterations = sp0.nIterations();
		//const Switch converged(sp0.converged());

		Info<< "    Pressure residual               = " << initialResidual << endl;
		if (initialResidual < pTol_)
		{
			pressureConverged = true;
		}
	}
	else
	{
		// If solverDict of p can't be found, don't consider pressure convergence status
		pressureConverged = true;
	}

	// Set weight w1 and run firstly
	if (!w1Converged_)
	{
		setUWeight(weightUCorr,w1_);

		scalar error1 = fabs(wake1_-wake);
		Info<< "    Solving Uw1, error              = " << error1 << endl;

		if ((error1 < wakeTol_) && pressureConverged)
		{
			w1Converged_ = true;
			runW2_ =  true; //enable running w2
			Info<< "    Wake at Uw1 is converged        = " << wake1_ << endl;
			resetFields(mesh);
		}
		else
		{
			w1Converged_ = false;
			runW2_ = false;
		}
		wake1_ = wake;
	}

	if (runW2_ && !w2Converged_)
	{
		setUWeight(weightUCorr,w2_);

		scalar error2 = fabs(wake2_-wake);
		Info<< "    Solving Uw2, error              = " << error2 << endl;

		if ((error2 < wakeTol_) && pressureConverged)
		{
			w2Converged_ = true;
			Info<< "    Wake at Uw2 is converged        = " << wake2_ << endl;
			resetFields(mesh);
		}
		else
		{
			w2Converged_ = false;
		}
		wake2_ = wake;
	}

	// Now w1Converged_, w2Converged_, runW2_ are true

	if (w1Converged_ && w2Converged_ && runW2_)
	{
		w1Converged_ = false;
		w2Converged_ = false;
		runW2_ = false;
		return true;
	}
	else
		return false;
}

Foam::scalar Foam::fv::wakeCalibrator::linearInterpolateUw()
{
	scalar w3 = w1_*(wake2_ - expectWake_)/(wake2_ - wake1_) + w2_*(expectWake_ - wake1_)/(wake2_ - wake1_);
	return w3;
}

void Foam::fv::wakeCalibrator::resetFields
(
	const fvMesh &mesh
)
{
	Info<< "    Reset field " << UName_ << " and " << pName_ << endl;
	const volVectorField& U = mesh.lookupObject<volVectorField>(UName_);
	const volScalarField& p = mesh.lookupObject<volScalarField>(pName_);

	// Create a non-constant reference to U and p
	volVectorField& U_nonconst = const_cast<volVectorField&>(U);
	volScalarField& p_nonconst = const_cast<volScalarField&>(p);

	// Reset fields
	forAll(U, cellI)
	{
		U_nonconst[cellI] = UInit_;
	}
	forAll(p, cellI)
	{
		p_nonconst[cellI] = pInit_;
	}
}

// Function to solve a linear system using Gaussian elimination
std::vector<scalar> Foam::fv::wakeCalibrator::solveLinearSystem(std::vector<std::vector<scalar>> A, std::vector<scalar> B) {
    int n = int(A.size());

    // Check if A is a square matrix
    if (n != B.size() || n == 0) {
        return std::vector<scalar>();
    }

    // Forward elimination
    for (int col = 0; col < n; col++) {
        // Find the pivot row
        int pivotRow = col;
        for (int i = col + 1; i < n; i++) {
            if (std::abs(A[i][col]) > std::abs(A[pivotRow][col])) {
                pivotRow = i;
            }
        }

        // Swap the current row with the pivot row
        std::swap(A[col], A[pivotRow]);
        std::swap(B[col], B[pivotRow]);

        // Make the diagonal element 1
        scalar pivotElement = A[col][col];
        if (pivotElement == 0.0) {
            return std::vector<scalar>();
        }

        for (int j = col; j < n; j++) {
            A[col][j] /= pivotElement;
        }
        B[col] /= pivotElement;

        // Eliminate other rows
        for (int i = 0; i < n; i++) {
            if (i != col) {
                scalar factor = A[i][col];
                for (int j = col; j < n; j++) {
                    A[i][j] -= factor * A[col][j];
                }
                B[i] -= factor * B[col];
            }
        }
    }

    return B;
}

// Function to generate a polynomial equation from two lists of data
std::vector<scalar> Foam::fv::wakeCalibrator::generatePolynomialEquation(std::vector<scalar> x, std::vector<scalar> y, int degree) {
    int n = int(x.size());

    // Create matrices to store the coefficient values
    std::vector<std::vector<scalar>> A(degree + 1, std::vector<scalar>(degree + 1, 0));
    std::vector<scalar> B(degree + 1, 0);

    // Populate the A and B matrices
    for (int i = 0; i <= degree; i++) {
        for (int j = 0; j <= degree; j++) {
            A[i][j] = 0;
            for (int k = 0; k < n; k++) {
                A[i][j] += std::pow(x[k], i + j);
            }
        }

        B[i] = 0;
        for (int k = 0; k < n; k++) {
            B[i] += y[k] * std::pow(x[k], i);
        }
    }

    std::vector<scalar> coefficients = solveLinearSystem(A, B);

    return coefficients;
}

// Function to evaluate a polynomial equation for a given x value
scalar Foam::fv::wakeCalibrator::evaluatePolynomial(std::vector<scalar> coefficients, scalar x) {
    scalar result = 0;
    int degree = int(coefficients.size()) - 1;

    for (int i = 0; i <= degree; i++) {
        result += coefficients[i] * std::pow(x, i);
    }

    return result;
}

// Function to evaluate suitable order
int Foam::fv::wakeCalibrator::evaluateOrder(std::vector<scalar> x, std::vector<scalar> y) {
    int iHighestOrder = int(x.size()) - 1;

    int iResultOrder = 1;
    scalar dMin_RMSE = DBL_MAX;
    for (int i = 1; i <= iHighestOrder; i++) {
        std::vector<scalar> coefficients = generatePolynomialEquation(x, y, i);

        scalar dMSE = 0;
        for (int j = 0; j < int(x.size()); j++) {
            scalar y_predict = evaluatePolynomial(coefficients, x.at(j));

            dMSE += (y.at(j) - y_predict) * (y.at(j) - y_predict);
        }
        dMSE /= int(x.size());

        scalar dRMSE = sqrt(dMSE);

        if (dRMSE < dMin_RMSE) {
            dMin_RMSE = dRMSE;
            iResultOrder = i;
        }

    }

    return iResultOrder;
}
// ************************************************************************* //
