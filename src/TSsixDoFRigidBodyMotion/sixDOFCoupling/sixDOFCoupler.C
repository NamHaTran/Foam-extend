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

#include "sixDOFCoupler.H"
#include "fvCFD.H"
#include "fvMesh.H"
#include "IFstream.H"
#include "sixDoFRigidBodyMotionSolver.H"
#include "cylindricalCS.H"
#include <cmath>

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sixDOFCoupler::sixDOFCoupler(const dictionary& dict, const fvMesh& mesh)
{
    bSixDOFCoupling_ = dict.lookupOrDefault
    (
        "sixDOFSolverCoupling",
        false
    );

    if (bSixDOFCoupling_)
    {
        if (mesh.foundObject<sixDoFRigidBodyMotionSolver>("dynamicMeshDict"))
        {
            const sixDoFRigidBodyMotionSolver& motionSolver = mesh.lookupObject
            <
                sixDoFRigidBodyMotionSolver
            >
            (
                "dynamicMeshDict"
            );
            
            //motion_ = const_cast<sixDoFRigidBodyMotion*>(motionSolver.motion());
            motion_ = &motionSolver.motion();

            // By these functions, the coupler can get be initialized a long time after 6DOF solver
            CoR_ = motion_->centreOfRotation();
            Q_ = motion_->orientation();
            //Info<< endl << "6-DoF coupling is enabled." << nl;
            //    << "    - Rigid body center of rotation = " << CoR_ << endl;
            //Info<< "    - Orientation tensor            = " << Q_ << endl;

            // Calculate initial Euler angles
            calcEulerAngles(Q_,phiIni_,thetaIni_,psiIni_);

            // First run is true when the coupler is initialized
            firstRun_ = true;

            // Get initial CoR from dynamicMeshDict
            dictionary dynMeshDict;
            IOobject dictIO
            (
                "dynamicMeshDict",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ
            );
            
            dynMeshDict = IOdictionary(dictIO);
            //dynMeshDict.lookup("centreOfMass") >> iniCoR_;
            // First, get the motionSolver name
            word motionSolverName = dynMeshDict.lookupOrDefault<word>("motionSolver", word::null);

            // Check in main dict first
            if (dynMeshDict.found("centreOfMass"))
            {
                dynMeshDict.lookup("centreOfMass") >> iniCoR_;
            }
            else if (!motionSolverName.empty()) // make sure motionSolver exists
            {
                word coeffDictName = motionSolverName + "Coeffs";

                if (dynMeshDict.subDict(coeffDictName).found("centreOfMass"))
                {
                    dynMeshDict.subDict(coeffDictName).lookup("centreOfMass") >> iniCoR_;
                }
            }
                
            // Generate axises
            vector Ox(1.0, 0.0, 0.0);
            vector Oy(0.0, 1.0, 0.0);
            vector Oz(0.0, 0.0, 1.0);
            
            Ox_ = Ox;
            Oy_ = Oy;
            Oz_ = Oz;
        }
        else
        {
            bSixDOFCoupling_ = false;
        }
    }
}

Foam::sixDOFCoupler::sixDOFCoupler()
{
    bSixDOFCoupling_ = false;
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
bool Foam::sixDOFCoupler::active() const
{
    return bSixDOFCoupling_;
}

//- Rotate vector
void Foam::sixDOFCoupler::rotateVector
(
    vector& vectorToRotate,
	vector rotationPoint,
	vector axis,
	scalar radians
) const
{
    // Declare and define the rotation matrix (from SOWFA)
    tensor RM;
    scalar angle = radians;
    RM.xx() = Foam::sqr(axis.x())
            + (1.0 - Foam::sqr(axis.x())) * Foam::cos(angle);
    RM.xy() = axis.x() * axis.y()
            * (1.0 - Foam::cos(angle)) - axis.z() * Foam::sin(angle);
    RM.xz() = axis.x() * axis.z()
            * (1.0 - Foam::cos(angle)) + axis.y() * Foam::sin(angle);
    RM.yx() = axis.x() * axis.y()
            * (1.0 - Foam::cos(angle)) + axis.z() * Foam::sin(angle);
    RM.yy() = Foam::sqr(axis.y())
            + (1.0 - Foam::sqr(axis.y())) * Foam::cos(angle);
    RM.yz() = axis.y() * axis.z()
            * (1.0 - Foam::cos(angle)) - axis.x() * Foam::sin(angle);
    RM.zx() = axis.x() * axis.z()
            * (1.0 - Foam::cos(angle)) - axis.y() * Foam::sin(angle);
    RM.zy() = axis.y() * axis.z()
            * (1.0 - Foam::cos(angle)) + axis.x() * Foam::sin(angle);
    RM.zz() = Foam::sqr(axis.z())
            + (1.0 - Foam::sqr(axis.z())) * Foam::cos(angle);

    // Rotation matrices make a rotation about the origin, so need to subtract
    // rotation point off the point to be rotated.
    vectorToRotate -= rotationPoint;

    // Perform the rotation.
    vectorToRotate = RM & vectorToRotate;

    // Return the rotated point to its new location relative to the rotation
    // point
    vectorToRotate += rotationPoint;
}

void Foam::sixDOFCoupler::updateByTimeStep
(
    vector& initVector,
    bool trans,
    bool rotate,
    bool rotateAroundInputCenter,
    vector inCoR
)
{
    //Get CoR
    point curCoR = motion_->centreOfRotation();

    if (firstRun_)
    {
        // Assume that the coupler is initialized after sixDoF solver a while,
        // The initVector must be transformed from very first position of the
        // sixDoF solver to the current position before updating it according
        // to sixDoF motion. 
        initVector += curCoR - iniCoR_;
        rotateVector(initVector, curCoR, Ox_, phiIni_);
        rotateVector(initVector, curCoR, Oy_, thetaIni_);
        rotateVector(initVector, curCoR, Oz_, psiIni_);
        firstRun_ = false;
    }

    //Get dt
    scalar dt = motion_->time().deltaTValue();

    //- Translate
    if (trans)
    {
        vector dX = motion_->v()*dt;
        initVector += dX;
    }
    
    //- Rotate
    if (rotate)
    {
        vector dTheta=motion_->omega()*dt;

        if (rotateAroundInputCenter)
        {
            rotateVector(initVector, inCoR, Ox_, dTheta.x());
            rotateVector(initVector, inCoR, Oy_, dTheta.y());
            rotateVector(initVector, inCoR, Oz_, dTheta.z());
        }
        else
        {
            rotateVector(initVector, curCoR, Ox_, dTheta.x());
            rotateVector(initVector, curCoR, Oy_, dTheta.y());
            rotateVector(initVector, curCoR, Oz_, dTheta.z());
        }
    }
}

void Foam::sixDOFCoupler::updateByCertainTime
(
    vector& initVector,
    bool trans,
    bool rotate,
    bool rotateAroundInputCenter,
    vector cenOfRot
)
{
    point curCoR = motion_->centreOfRotation();
    
    if (firstRun_)
    {
        // Assume that the coupler is initialized after sixDoF solver a while,
        // The initVector must be transformed from very first position of the
        // sixDoF rigid body to the current position before updating it according
        // to sixDoF motion. 
        initVector += curCoR - iniCoR_;
        rotateVector(initVector, curCoR, Ox_, phiIni_);
        rotateVector(initVector, curCoR, Oy_, thetaIni_);
        rotateVector(initVector, curCoR, Oz_, psiIni_);
        firstRun_ = false;
    }

    //Get current orientation and CoR
    tensor curQ = motion_->orientation();

    //Calculate dAngle and dX
    vector dX = curCoR - CoR_;
    scalar phi(0), theta(0), psi(0);
    scalar curPhi(0), curTheta(0), curPsi(0);

    calcEulerAngles(Q_,phi,theta,psi);
    calcEulerAngles(curQ,curPhi,curTheta,curPsi);
    
    //- Translate
    if (trans)
    {
        initVector += dX;
    }
    
    //- Rotate
    if (rotate)
    {
        if (rotateAroundInputCenter)
        {
            rotateVector(initVector, cenOfRot, Ox_, curPhi-phi);
            rotateVector(initVector, cenOfRot, Oy_, curTheta-theta);
            rotateVector(initVector, cenOfRot, Oz_, curPsi-psi);
        }
        else
        {
            rotateVector(initVector, curCoR, Ox_, curPhi-phi);
            rotateVector(initVector, curCoR, Oy_, curTheta-theta);
            rotateVector(initVector, curCoR, Oz_, curPsi-psi);
        }
    }
}

void Foam::sixDOFCoupler::getBodyCoM(vector& initVector)
{
    initVector = motion_->centreOfRotation();
}

void Foam::sixDOFCoupler::storeCurrentMotionState()
{
    Q_ = motion_->orientation();
    CoR_ = motion_->centreOfRotation();
}

void Foam::sixDOFCoupler::calcEulerAngles
(
    const tensor& Q, 
    scalar& phi, 
    scalar& theta, 
    scalar& psi
)
{
    theta = asin(Q(2,0));

    if (cos(theta) > 1e-6)
    {
        phi = std::atan2(-Q(2,1), Q(2,2));
        psi = std::atan2(-Q(1,0), Q(0,0));
    }
    else
    {
        phi = 0;
        psi = std::atan2(Q(0,1), Q(1,1));
    }
    
}
// ************************************************************************* //
