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
    Foam::sixDOFCoupler

Description
    Class used to move vectors and points according to the motion of 
    a 6 DOF (Degrees of Freedom) body.
    
    The class provides 2 functions to update vectors and points at each
    time step and after a certain duration.

Note
    Orientation tensor of motion is
    | cos(theta)cos(psi)    cos(phi)sin(psi) + sin(phi)sin(theta)cos(psi)   sin(phi)sin(psi) - cos(phi)sin(theta)cos(psi)|
    | -cos(theta)sin(psi)   cos(phi)cos(psi) - sin(phi)sin(theta)sin(psi)   sin(phi)cos(psi) + cos(phi)sin(theta)sin(psi)|
    | sin(theta)            -sin(phi)cos(theta)                             cos(phi)cos(theta)                           |
    where the rotations are about the X, Y and Z axes with angles phi, theta and psi
\*---------------------------------------------------------------------------*/

#ifndef sixDOFCoupler_H
#define sixDOFCoupler_H

#include "vector.H"
#include "IFstream.H"
#include "sixDoFRigidBodyMotion.H"
#include "fvMesh.H"
#include "cylindricalCS.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class sixDOFCoupler Declaration
\*---------------------------------------------------------------------------*/

class sixDOFCoupler
{
protected:

    // Protected Data

        //- Coupling with 6DOF solver
        bool bSixDOFCoupling_;
        const sixDoFRigidBodyMotion* motion_;

        //- Axises of Cartesian coordinates system
        Foam::vector Ox_;
        Foam::vector Oy_;
        Foam::vector Oz_;

        //- Orientation tensor
        tensor Q_;

        //- CoR
        point CoR_;

        //- Initial Euler angles
        scalar phiIni_;
        scalar thetaIni_;
        scalar psiIni_;

        //- Initial CoR in dictionary
        point iniCoR_;

        //- First run flag
        bool firstRun_;

public:

    // Constructors
        //- Construct from dictionary
        sixDOFCoupler(const dictionary& dict, const fvMesh& mesh);

        //- Empty constructor, equal to no 6 DOF coupling
        sixDOFCoupler();

        //- No copy construct
        sixDOFCoupler(const sixDOFCoupler&) = delete;

        //- No copy assignment
        void operator=(const sixDOFCoupler&) = delete;

    //- Destructor
        virtual ~sixDOFCoupler() = default;

    // Member functions

        //- Check coupler is activated
        bool active() const;

        //- Rotate vector
        void rotateVector
        (
            vector& vectorToRotate,
            vector rotationPoint,
            vector axis,
            scalar radians
        ) const;

        //- Calculate new position/vector by time step
        void updateByTimeStep
        (
            vector& initVector,           //vector to update
            bool trans,                   //allow translating
            bool rotate,                  //allow rotating
            bool rotateAroundInputCenter, //rotate around input center or not, in case not, will rotate around dynamic body's CoR
            vector inCoR                  //input rotating center in case rotateAroundInputCenter = true
        );

        //- Calculate new position/vector when this function is called
        void updateByCertainTime
        (
            vector& initVector,           //vector to update
            bool trans,                   //allow translating
            bool rotate,                  //allow rotating
            bool rotateAroundInputCenter, //rotate around input center or not, in case not, will rotate around dynamic body's CoR
            vector inCoR                  //input rotating center in case rotateAroundInputCenter = true
        );

        //- Just return body's CoM in case anyone want to get it
        void getBodyCoM(vector& initVector);

        //- Calculate orientation angles from orientation tensor
        void calcEulerAngles
        (
            const tensor& Q, 
            scalar& phi, 
            scalar& theta, 
            scalar& psi
        );

        //- Store current motion state
        void storeCurrentMotionState();

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
