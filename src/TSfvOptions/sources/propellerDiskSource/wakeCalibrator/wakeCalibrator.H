/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2012-2014 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

Class
    Foam::wakeCalibrator
\*---------------------------------------------------------------------------*/

#ifndef wakeCalibrator_H
#define wakeCalibrator_H

#include "dictionary.H"
//#include "runTimeSelectionTables.H"
#include "fvMesh.H"
//#include "IFstream.H"
#include "DynamicList.H"
#include "fvCFD.H"
#include <vector>
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class wakeCalibrator Declaration
\*---------------------------------------------------------------------------*/
namespace fv
{
class wakeCalibrator
{
protected:

        //- Flag of enabling calibrator
        bool bCalib_;

		//- Propeller diameter
		scalar propD_;

		//- Expected wake
		scalar expectWake_;

		//- Inflow speed
		scalar URef_;

		//- Convergence criteria
		scalar tol_;

		//- Convergence criteria of wake factor
		scalar wakeTol_;

		//- Convergence criteria of pressure field
		scalar pTol_;

		//- Initial values of w1_ and w2_
		scalar iniW1_;
		scalar iniW2_;

		//- Initial conditions needed to restart the case
		word UName_;
		word pName_;
		Foam::vector UInit_;
		Foam::scalar pInit_;
		//Foam::scalar kInit_;
		//Foam::scalar omegaInit_;
		//Foam::scalar epsilonInit_;

		//- List advance ratio
		std::vector<scalar> jList_;

		//- List propeller speed [rad/s]
		std::vector<scalar> nList_;

		//- List weights
		std::vector<scalar> UwList_;

		//- Pointer to running case
		label ptr_;

		//- Flag of finish calibration
		bool finishRunning_;

		//- Attributes of bisection loop
			
			//- Weight of U
			scalar w1_;
			scalar w2_;

			//- Wake
			scalar wake1_;
			scalar wake2_;

			//- Check convergence
			bool w1Converged_;
			bool w2Converged_;

			//- Check running
			bool runW2_;

		//- Protected member functions

			//- Calculate wake factor
			bool calcWake
			(
				const fvMesh &mesh,
				List<scalar> &weightUCorr,
				scalar wake
			);

			//- Linear interpolate Uw
			Foam::scalar linearInterpolateUw();

			//- Set correction coeff to weightUCorr list
			void setUWeight(List<scalar> &weightUCorr, scalar coeff);

			//- Set speed to propellerDisk model
			Foam::scalar setPropSpeed() const;

			//- Reset fields
			void resetFields(const fvMesh &mesh);

// *******************************************************************//


public:

// Constructors
	    
	//- Construct from dictionary
	wakeCalibrator(const dictionary& dict);

	//- No copy construct
	wakeCalibrator(const wakeCalibrator&) = delete;

	//- No copy assignment
	void operator=(const wakeCalibrator&) = delete;	     
		    
//- Destructor
    virtual ~wakeCalibrator() = default;
        
// Member functions
	bool active() const;

	//- Bisection loop
	Foam::scalar doCalib
	(
		const fvMesh &mesh,
		List<scalar> &weightUCorr,
		scalar wake
	);

	// Function to solve a linear system using Gaussian elimination
	std::vector<scalar> solveLinearSystem(std::vector<std::vector<scalar>> A, std::vector<scalar> B);

	// Function to generate a polynomial equation from two lists of data
	std::vector<scalar> generatePolynomialEquation(std::vector<scalar> x, std::vector<scalar> y, int degree);

	// Function to evaluate a polynomial equation for a given x value
	scalar evaluatePolynomial(std::vector<scalar> coefficients, scalar x);

	// Function to evaluate suitable order
	int evaluateOrder(std::vector<scalar> x, std::vector<scalar> y);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
