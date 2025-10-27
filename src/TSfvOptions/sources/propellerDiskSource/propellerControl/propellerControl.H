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
    Foam::propellerControl
\*---------------------------------------------------------------------------*/

#ifndef propellerControl_H
#define propellerControl_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "fvMesh.H"
#include "IFstream.H"
#include "DynamicList.H"
#include "fvCFD.H"
#include <vector>
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class propellerControl Declaration
\*---------------------------------------------------------------------------*/
namespace fv
{
class propellerControl
{
protected:

        // - Coupling with propeller control 
        bool bPropellerControl_;

		const scalar TMin_ = 1.0;

		//- Coefficients dictionary
        //IOdictionary resultDict_;

        // - Average thrust of a sample time 
        scalar averT_;

        // - Average resistance of a sample time 
        scalar averR_;

        // - Average rotation speed of a sample time
        scalar averRPS_;

		// - Current thrust
		scalar currT_;

		// - Current resistance
		scalar currR_;

		// - Current rotation speed
		scalar currRPS_;
        
        label pimpleCounter_;

		label sampleCounter_;
		
        // - Active time
        scalar activeTime_;

        // - Number of maximum outerCorrector
        scalar nMaximumOuterCorrector_;

		// - Sample time interval to calculate average values
        scalar sampleTime_;

		// - Accumulate time
		scalar timeAccum_;

		// - Direction of ship resistance
		vector resistanceDir_;

        scalar rps_;
		
		scalar relaxTime_;

        word patchName_;

		// - True if the controller is called at the 1st time
		bool bFirstRun_;

		// - Skin friction correction
		bool bSFC_;
		scalar SFC_;

// *******************************************************************//


public:

// Constructors
	    
	//- Construct from dictionary
	propellerControl(const dictionary& dict, const fvMesh& mesh);

	//- No copy construct
	propellerControl(const propellerControl&) = delete;

	//- No copy assignment
	void operator=(const propellerControl&) = delete;	     
		    
//- Destructor
    virtual ~propellerControl() = default;
        
// Member functions

	//- Get SFC
	void getSFC(const dictionary &dict, const fvMesh &mesh);

	//- Calculate skin friction resistance coefficient from Reynolds
	Foam::scalar calcCf(Foam::scalar Rn, word CFEqn) const;

	//- Solve Karman-Schoeherr
	Foam::scalar KarmanSchoeherr(Foam::scalar Rn) const;
       	
	//- Get counter for propeller control 
	label getCounter() const;
	
	void setCounter(label i);
	
	// Check propeller control is activated
	bool active() const;

	// -  Calculate the linearization coefficient beta 
	scalar calculateBeta
	(
		const scalar thrust, 
		const scalar rps
	) const;

	// - Calculate the rps within the blade pass period 
	scalar calculateDnDT
	(
		const scalar thrust, 
		const scalar res, 
		const scalar beta, 
		const scalar rps_prev, 
		const scalar relaxTime
	) const;

	// - Average value 
	scalar averageValue(const std::vector<scalar>& vector) const;

	// - Get the force X
	//void resistanceHullForce(const scalar forceX) const;

	// - Propeller control loop
	scalar propellerControlLoop
	(
		scalar thrust,
		const scalar dt,
		const fvMesh& mesh,
		const scalar currentOmega
	);

	void writePropSpeed(const fvMesh& mesh, const scalar rpm) const;

	Foam::scalar readPropSpeed
	(
		const dictionary &fvOptionsDict,
		const fvMesh &mesh
	) const;

	// - Return resistance dir
	Foam::vector getResistanceDir() const;

	// - Read a number from file
	Foam::scalar readNumberFromFile(const std::string& fileName, const fvMesh &mesh);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
