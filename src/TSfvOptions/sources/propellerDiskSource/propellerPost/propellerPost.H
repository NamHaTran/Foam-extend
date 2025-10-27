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
    Foam::propellerPost
\*---------------------------------------------------------------------------*/

#ifndef propellerPost_H
#define propellerPost_H

//Post items
#include "propellerWakeProbe.H"
#include "propellerWakeField.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class propellerPost Declaration
\*---------------------------------------------------------------------------*/
namespace fv
{
class propellerPost
{
protected:

        bool bPostObjActive_;

        //- Rotor local cylindrical coordinate system (r-theta-z)
        coordSystem::cylindrical coordSys_;

        //- Post items
            
            // Wake probe
            propellerWakeProbe probeObj_;

            // Wake field
            propellerWakeField wFieldObj_;

// *******************************************************************//


public:

// Constructors
	    
	//- Construct from dictionary 
	propellerPost
    (
        const dictionary& propDict,
        const fvMesh& mesh,
        labelList& cells
    ); 
		    
//- Destructor
    virtual ~propellerPost() = default;
        
// Member functions

    //- Read dictionary
    void read(const dictionary& dict);

    //- Set coordinate system
    void setCoordSys(coordSystem::cylindrical coordSys);

    //- Return status of post object
    bool active() const;

    //- Initialize post objects
    void initialize();

    //- Execute post objects
    void execute(coordSystem::cylindrical coordSys);

    //- Check active of post object
    static bool checkActive(const dictionary& propDict)
    {
	    return propDict.lookupOrDefault("monitor", false);
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
