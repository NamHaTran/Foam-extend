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
    Foam::propellerWakeProbe
\*---------------------------------------------------------------------------*/

#ifndef propellerWakeProbe_H
#define propellerWakeProbe_H

//#include "dictionary.H"
#include "propellerWakeField.H"
#include "cylindricalCS.H"
#include "fvMesh.H"
#include "IFstream.H"
#include "DynamicList.H"
#include "fvCFD.H"
#include <vector>
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class propellerWakeProbe Declaration
\*---------------------------------------------------------------------------*/
namespace fv
{
class propellerWakeProbe
:
    public fv::propellerWakeField
{
protected:
        const word postName_ = "WakeProbe";

        //- Non dimensional radious list
        List<scalar> RList_;

        //- Propeller radius
        scalar R_;
        
        //- Step in degree
        scalar step_;

        //- General Angle list
        std::vector<std::vector<scalar>> angle_;

        //- Local Angle list of each processor
        std::vector<std::vector<scalar>> lAngle_;

        //- List of probe points of all annulies
        std::vector<std::vector<point>> listPoints_;

        //- List of probe cells of each annuli
        std::vector<std::vector<label>> probeCells_;


// *******************************************************************//


public:

// Constructors
	    
	//- Construct from dictionary 
	propellerWakeProbe
    (
        const dictionary& propDict,
        const fvMesh& mesh,
        labelList& cells,
        bool bPostObjActive
    ); 
		    
//- Destructor
    virtual ~propellerWakeProbe() = default;
        
// Member functions

    //- Read dict
    virtual void read(const dictionary& propDict);

    //- Generate coordinates of probing points
    virtual void generateProbePointCoord();

    //- Rotate point
    void rotatePoint
    (
        point& vectorToRotate,
        point rotationPoint,
        vector axis,
        scalar radians
    );

    //- Generate a list of probing cells
    virtual void genListProbeCells();

    //- Write data to file
    virtual void writeToFile(List<scalar>& angleList, List<scalar>& wakeList, label nAnnu) const;

    //- Make folder
    virtual void makeFolder() const;

    //- Sort list from smallest to largest
    virtual bool sortLists(List<scalar>& source, List<scalar>& target);

    //- Execute post
    virtual void execute();

    //- Calculate
    virtual void calculate();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
