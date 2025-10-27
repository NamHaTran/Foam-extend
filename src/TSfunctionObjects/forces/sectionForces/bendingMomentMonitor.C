/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018-2022 OpenCFD Ltd.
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

#include "bendingMomentMonitor.H"
#include "fvCFD.H"
#include "fvMesh.H"
#include "cartesianCS.H"
#include <cmath>
// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //
const Foam::Enum
<
    Foam::bendingMomentMonitor::calcOption
>
Foam::bendingMomentMonitor::calcOptionNames_
({
    { calcOption::ifTan1, "tangent1" },
    { calcOption::ifTan2, "tangent2" },
    { calcOption::ifBoth, "both" },
});

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::bendingMomentMonitor::bendingMomentMonitor
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    sampledSurfaceObj_(name, runTime, dict.subDict("crossSectionData").subDict("sampleSurfaces"))
{
    read(dict.subDict("crossSectionData"));
}

Foam::bendingMomentMonitor::bendingMomentMonitor
(
    const word& name,
    const objectRegistry& obr,
    const dictionary& dict
)
:
    sampledSurfaceObj_(name, obr, dict.subDict("crossSectionData").subDict("sampleSurfaces"))
{
    read(dict.subDict("crossSectionData"));
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::bendingMomentMonitor::prepare
(
    List<coordSystem::cartesian> localCS
)
{
    localCS_ = localCS;
    nSections_ = localCS_.size();
}

bool Foam::bendingMomentMonitor::read(const dictionary& dict)
{
    calcOptionNames_.readEntry("shearForceMonDir", dict, calcOpt_);
    dict.lookup("maxBendMonStartTime") >> startTime_;
    maxBendChanged_ = false;

    // Set initial values
    vector zero(0, 0, 0);

    gMaxBending_ = zero;
    gMaxScalarBending_ = 0;
    gMaxBendingLoc_ = zero;
    lMaxBending_ = zero;
    lMaxScalarBending_ = 0;
    lMaxBendingLoc_ = zero;

    return true;
}

void Foam::bendingMomentMonitor::getCurrentTime(scalar currTime)
{
    currTime_ = currTime;
}

void Foam::bendingMomentMonitor::execute
(
    List<vector> &bendingMoment,

    // Outputs
    //- Global max bending moment
    vector &gMaxBending,

    //- Scalar global max bending
    scalar &gMaxScalarBending,

    //- Location of global maximum bending
    point &gMaxBendingLoc,

    //- Local max bending moment
    vector &lMaxBending,

    //- Scalar local max bending
    scalar &lMaxScalarBending,

    //- Location of local maximum bending
    point &lMaxBendingLoc
)
{
    if (currTime_ >= startTime_)
    {
        scalar localMaxBending = 0;
        label maxBendSec(0);
        for (label isec = 0; isec < nSections_; isec++)
        {
            /* This piece of code is in sectionForces
            bendingMoments_[iplane].x() = 0; // no bending moment around normal axis
            bendingMoments_[iplane].y() = simpson(ft2Left,xLeft); //tangential component 1 causes moment around tangential2 axis
            bendingMoments_[iplane].z() = simpson(ft1Left,xLeft); //tangential component 2 causes moment around tangential1 axis
            */
            switch (calcOpt_)
            {
                case ifTan1: // monitor bending moment causes by shear force on tangential component 1
                {
                    if (localMaxBending <= mag(bendingMoment[isec].y()))
                    {
                        localMaxBending = mag(bendingMoment[isec].y());
                        maxBendSec = isec;
                    }
                    break;
                }
                case ifTan2: // monitor bending moment causes by shear force on tangential component 2
                {
                    if (localMaxBending <= mag(bendingMoment[isec].z()))
                    {
                        localMaxBending = mag(bendingMoment[isec].z());
                        maxBendSec = isec;
                    }
                    break;
                }
                case ifBoth:
                {
                    if (localMaxBending <= mag(bendingMoment[isec]))
                    {
                        localMaxBending = mag(bendingMoment[isec]);
                        maxBendSec = isec;
                    }
                    break;
                }
                default:
                {
                    FatalErrorInFunction
                        << "Unknown shearForceMonDir option" << abort(FatalError);
                }
            }
        }

        // Store local values
        lMaxScalarBending_ = localMaxBending;
        lMaxBendingLoc_ = localCS_[maxBendSec].origin();
        lMaxBending_ = bendingMoment[maxBendSec];

        if (lMaxScalarBending_ >= gMaxScalarBending_)
        {
            gMaxScalarBending_ = lMaxScalarBending_;
            gMaxBending_ = lMaxBending_;
            gMaxBendingLoc_ = lMaxBendingLoc_;

            maxBendChanged_ = true;
        }
        else
        {
            maxBendChanged_ = false;
        }

        if (maxBendChanged_)
        {
            sampledSurfaceObj_.write();
        }
    }
    // Output
    gMaxBending = gMaxBending_;
    gMaxScalarBending = gMaxScalarBending_;
    gMaxBendingLoc = gMaxBendingLoc_;
    lMaxBending = lMaxBending_;
    lMaxScalarBending = lMaxScalarBending_;
    lMaxBendingLoc = lMaxBendingLoc_;
}
// ************************************************************************* //
