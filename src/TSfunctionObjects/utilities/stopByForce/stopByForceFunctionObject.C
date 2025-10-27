/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2016 OpenFOAM Foundation
    Copyright (C) 2016-2021 OpenCFD Ltd.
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

#include "stopByForceFunctionObject.H"
#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(stopByForceFunctionObject, 0);

    addToRunTimeSelectionTable
    (
        functionObject,
        stopByForceFunctionObject,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::stopByForceFunctionObject::stopByForceFunctionObject
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    timeFunctionObject(name, runTime)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::stopByForceFunctionObject::read
(
    const dictionary& dict
)
{
    dict.lookup("sampleTime") >> sampleTime_;
    dict.lookup("direction") >> direction_;
    dict.lookup("patch") >> patchName_;
    dict.lookup("percentTolerance") >> percentTol_;

    // Normalize resistanceDir
    scalar resDirMag = mag(direction_);
    direction_.x() = direction_.x() / resDirMag;
    direction_.y() = direction_.y() / resDirMag;
    direction_.z() = direction_.z() / resDirMag;

    // Initital values
    prevF_ = 0.0;
    timeAccum_ = 0.0;
    counter_=0;
    averF_=0.0;

    return true;
}


bool Foam::functionObjects::stopByForceFunctionObject::execute()
{
    //const_cast<Time&>(time_).setEndTime(dimensionedScalar("tmp",dimTime,2.));

    const fvMesh & mesh = time_.db().parent().lookupObject<fvMesh>("region0");
    auto *ptr = mesh.getObjectPtr<volVectorField>(("force")); // - Get the force pointer at specified patch name

    if (ptr)
    {
        auto force = sum(ptr->boundaryFieldRef()[mesh.boundaryMesh().findPatchID(patchName_)]);
        reduce(force, sumOp<vector>());

        // Dot product of force and direction_ vector
        scalar forceMag = mag(force.x() * direction_.x() + force.y() * direction_.y() + force.z() * direction_.z());

        // Calculate difference
        scalar tempAverF(0.0);
        if (counter_==0)
            tempAverF = prevF_;
        else
            tempAverF = averF_/counter_;

        scalar error = mag(1-tempAverF/forceMag)*100;
        
        // Check convergence
        if (error<percentTol_)
        {
            timeAccum_ += mesh.time().deltaTValue();
            counter_++;
            averF_ += forceMag;

            Info<< type() << " " << name() << " write:" << endl
                 << "        Accumulated time = " << timeAccum_ << endl
                 << "        Force difference = " << error << endl
                 << "        Average force    = " << averF_/counter_ << endl << endl;
        }
        else
        {
            // Reset counter and averF_
            counter_ = 0;
            averF_ = 0;
            timeAccum_ = 0;
	    Info<< type() << " " << name() << " write:" << endl
                 << "        Force difference = " << error << endl;
        }

        // Stop case if timeAccum_ >= sampleTime_
        if (timeAccum_ >= sampleTime_)
        {
            // Get current time
            // scalar endTime = mesh.time().value() + mesh.time().deltaTValue();
            // const_cast<Time&>(time_).setEndTime(dimensionedScalar("tmp",dimTime,endTime));
            const_cast<Time&>(time_).writeAndEnd();
        }

        prevF_ = forceMag;
    }
    else
    {
        FatalErrorInFunction
                << "Cannot find any force monitor\n" << abort(FatalError);
    }    
    
    return true;
}


bool Foam::functionObjects::stopByForceFunctionObject::write()
{
    return true;
}


// ************************************************************************* //
