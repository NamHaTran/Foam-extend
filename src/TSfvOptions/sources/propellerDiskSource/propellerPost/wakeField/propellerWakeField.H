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
    Foam::propellerWakeField
\*---------------------------------------------------------------------------*/

#ifndef propellerWakeField_H
#define propellerWakeField_H

#include "cylindricalCS.H"
#include "fvMesh.H"
#include <vector>
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class propellerWakeField Declaration
\*---------------------------------------------------------------------------*/
namespace fv
{
class propellerWakeField
{
protected:
        const word postName_ = "WakeField";

        bool bPost_;

        //- Flag to detect whether the post object (item to manage propellerWakeField) is active
        bool bPostObjActive_;

        //- Reference velocity (or ship velocity in case of self-propulsion)
        scalar URef_;

        //- Mesh reference
        const fvMesh& mesh_;

		//- List of cell Id in propeller's cellzone
        labelList& cells_;

        //- UName
        word UName_;

        //- Distance to select probing points
        scalar dist_;

        //- Flag of following write setting in controlDict
        bool bWriteByControlDict_;

        //- Write interval
        scalar writeInterval_;

        //- Maximum outer corrector is read from fvSolution
        label nMaximumOuterCorrector_;

        //- Rotor local cylindrical coordinate system (r-theta-z)
        coordSystem::cylindrical coordSys_;

        scalar currentTime_;
        label pimpleCounter_;

        // List of probe cells
        List<label> probeCells_;

        // List processor rank where probing cells are found
        List<label> procRankFound_;

// *******************************************************************//


public:

// Constructors
	    
	//- Construct from dictionary 
	propellerWakeField
    (
        const dictionary& propDict,
        const fvMesh& mesh,
        labelList& cells,
        bool bPostObjActive
    ); 
		    
//- Destructor
    virtual ~propellerWakeField() = default;
        
// Member functions

    //- Read dictionary
    virtual void read(const dictionary& propDict);

    //- Set coordinate system
    virtual void setCoordSys(coordSystem::cylindrical coordSys);

    //- Read fvSolution
    virtual void readfvSolutionDict();

    //- Check Status
    virtual bool active() const;

    //- Generate list of probing cells
    virtual void genListProbeCells();

    //- Execution
    virtual void execute();

    //- Write
    virtual void calculate() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
