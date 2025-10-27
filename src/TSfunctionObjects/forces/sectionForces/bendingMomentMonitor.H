/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2018-2020 OpenCFD Ltd.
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
    Foam::bendingMomentMonitor

Description
    Class used to monitor bending moment in sectionForces function object.

Note
    
\*---------------------------------------------------------------------------*/

#ifndef bendingMomentMonitor_H
#define bendingMomentMonitor_H

#include "sampledSurfaces.H"
#include "cartesianCS.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class bendingMomentMonitor Declaration
\*---------------------------------------------------------------------------*/

class bendingMomentMonitor
{
public:
    // Public Enumerations

        //- Calculation options
        enum calcOption
        {
            ifTan1,
            ifTan2,
            ifBoth
        };
        // - ifTan1: Monitor bending moment caused by the shear force along the "tangent" axis of each section.
        // - ifTan2: Monitor bending moment caused by the shear force along the tangent2 axis,
        //            which is defined as the cross product of the "normal" and "tangent" vectors.
        // - ifBoth: Monitor bending moment caused by the resultant tangential shear force
        //            (i.e., combined effect of shear forces along both tangent1 and tangent2).

        //- Names for calcOption
        static const Enum<calcOption> calcOptionNames_;

protected:

    // Protected Data
        //- Sampled surface object
        Foam::sampledSurfaces sampledSurfaceObj_;

        //- Bending moment
        //List<vector> bendingMoments_;

        //- List of local coordinate systems of each section
        List<coordSystem::cartesian> localCS_;

        //- Number of sections
        label nSections_;

        //- Calculation option
        calcOption calcOpt_;

        //- Vector of global max bending moment
        vector gMaxBending_;

        //- Scalar global max bending
        scalar gMaxScalarBending_;

        //- Location of global maximum bending
        point gMaxBendingLoc_;

        //- Vector of local max bending moment
        vector lMaxBending_;

        //- Scalar local max bending
        scalar lMaxScalarBending_;

        //- Location of local maximum bending
        point lMaxBendingLoc_;

        //- Start time of monitoring max bending moment
        scalar startTime_;

        //- Current time
        scalar currTime_;

        //- Flag of maximum value changed
        bool maxBendChanged_;

public:

    // Constructors
        //- Construct from dictionary
        bendingMomentMonitor
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );

        bendingMomentMonitor
        (
            const word& name,
            const objectRegistry& obr,
            const dictionary& dict
        );

        //- No copy construct
        bendingMomentMonitor(const bendingMomentMonitor&) = delete;

        //- No copy assignment
        void operator=(const bendingMomentMonitor&) = delete;

    //- Destructor
        virtual ~bendingMomentMonitor() = default;

    // Member functions

        //- Prepare monitor
        void prepare
        (
            List<coordSystem::cartesian> localCS
        );

        bool read(const dictionary& dict);

        void getCurrentTime(scalar currTime);

        void execute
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
        );

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
