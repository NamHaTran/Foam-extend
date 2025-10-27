/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2012-2016 OpenFOAM Foundation
    Copyright (C) 2016-2020 OpenCFD Ltd.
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

#include "wakeField.H"
#include "volFields.H"
#include "uniformDimensionedFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(wakeField, 0);
    addToRunTimeSelectionTable(functionObject, wakeField, dictionary);
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField> Foam::functionObjects::wakeField::calcWakeField
(
    const volVectorField& U
)
{
    // Initialise to the wakeField reference level
    auto tresult =
        tmp<volScalarField>::New
        (
            IOobject
            (
                scopedName("U"),
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ
            ),
            mesh_,
            dimensionedScalar("U", dimVelocity, Zero)
        );

    volScalarField& result = tresult.ref();

    // Update direction according to sixDoF motion
    if (coupler_.active())
    {
        // Update
        vector O(0.0,0.0,0.0);
        
        // For vector
        coupler_.updateByTimeStep
        (
            direction_,      
            false,  // don't translate it
            true,   // rotate it
            true,   // around input center
            O // which is (0 0 0)
        );

        // Store current motion state to calculate the tranformation difference next time
        coupler_.storeCurrentMotionState();
    }

    result = mag(U & direction_)/mag(Uref_);

    return tresult;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::functionObjects::wakeField::calc()
{
    if (foundObject<volVectorField>(UName_))
    {
        const volVectorField& U = lookupObject<volVectorField>(UName_);

        auto tp = tmp<volScalarField>::New
        (
            IOobject
            (
                resultName_,
                U.mesh().time().timeName(),
                U.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::REGISTER
            ),
            calcWakeField(U)
        );

        return store(resultName_, tp);
    }

    return false;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::wakeField::wakeField
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fieldExpression(name, runTime, dict, "U"),
    coupler_(dict,mesh_)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::wakeField::read(const dictionary& dict)
{
    Info<< type() << " " << name() << ":" << nl;

    UName_   = dict.getOrDefault<word>("U", "U");
    resultName_ = dict.getOrDefault<word>("result", "wakeField");
    dict.lookup("direction") >> direction_;
    dict.lookup("Uref") >> Uref_;

    Info<< "    Uref      = " << Uref_ << nl;
    Info<< "    direction = " << direction_ << nl;

    if (coupler_.active())
    {
        Info<< "    SixDOF coupling is activated" << nl;
    }

    Info<< endl;

    return true;
}


// ************************************************************************* //
