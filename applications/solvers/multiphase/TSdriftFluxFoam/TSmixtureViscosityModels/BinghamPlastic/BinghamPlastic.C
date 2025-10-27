/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2015 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

#include "BinghamPlastic.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcGrad.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace mixtureViscosityModels
{
    defineTypeNameAndDebug(BinghamPlastic, 0);

    addToRunTimeSelectionTable
    (
        mixtureViscosityModel,
        BinghamPlastic,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
/*
Foam::mixtureViscosityModels::BinghamPlastic::BinghamPlastic
(
    const word& name,
    const dictionary& viscosityProperties,
    const volVectorField& U,
    const surfaceScalarField& phi
)
:
    plastic(name, viscosityProperties, U, phi, typeName),
    yieldStressCoeff_
    (
        "BinghamCoeff",
        dimensionSet(1, -1, -2, 0, 0),
        plasticCoeffs_
    ),
    yieldStressExponent_
    (
        "BinghamExponent",
        dimless,
        plasticCoeffs_
    ),
    yieldStressOffset_
    (
        "BinghamOffset",
        dimless,
        plasticCoeffs_
    ),
    U_(U)
{}
*/
Foam::mixtureViscosityModels::BinghamPlastic::BinghamPlastic
(
    const word& name,
    const dictionary& viscosityProperties,
    const volVectorField& U,
    const surfaceScalarField& phi
)
:
    plastic(name, viscosityProperties, U, phi, typeName),
    // initialize dimensionedScalar firstly with dimension and zero
    yieldStressCoeff_(dimensionedScalar("zero", dimPressure, 0.0)),
    yieldStressExponent_(dimensionedScalar("zero", dimless, 0.0)),
    yieldStressOffset_(dimensionedScalar("zero", dimless, 0.0)),
    yieldStressConst_(dimensionedScalar("zero", dimPressure, 0.0)),
    alphaThreshold_(dimensionedScalar("zero", dimless, 0.0)),
    U_(U)
{
    // Select model
    yieldStressModel_ = parseYieldStressModel
    (
        plasticCoeffs_.lookupOrDefault<word>("yieldStressModel", "powerLaw")
    );

    // ===== power-law params =====
    {
        const scalar coeffVal =
            plasticCoeffs_.lookupOrDefault<scalar>("BinghamCoeff", 0.0);
        yieldStressCoeff_ = dimensionedScalar
        (
            "BinghamCoeff",
            dimensionSet(1,-1,-2,0,0,0,0), // [Pa]
            coeffVal
        );

        const scalar expVal =
            plasticCoeffs_.lookupOrDefault<scalar>("BinghamExponent", 1.0);
        yieldStressExponent_ = dimensionedScalar
        (
            "BinghamExponent",
            dimless,
            expVal
        );

        const scalar offsetVal =
            plasticCoeffs_.lookupOrDefault<scalar>("BinghamOffset", 0.0);
        yieldStressOffset_ = dimensionedScalar
        (
            "BinghamOffset",
            dimless,
            offsetVal
        );
    }

    // ===== constant model params (paper) =====
    {
        const scalar suVal =
            plasticCoeffs_.lookupOrDefault<scalar>("yieldStressConst", 0.0);
        yieldStressConst_ = dimensionedScalar
        (
            "yieldStressConst",
            dimensionSet(1,-1,-2,0,0,0,0), // [Pa]
            suVal
        );

        const scalar alphaThreshVal =
            plasticCoeffs_.lookupOrDefault<scalar>("alphaThreshold", 0.0);
        alphaThreshold_ = dimensionedScalar
        (
            "alphaThreshold",
            dimless,
            alphaThreshVal
        );
    }

    if (yieldStressModel_ == YieldStressModel::constant && yieldStressConst_.value() <= 0)
    {
        WarningInFunction
            << "yieldStressModel=constant but yieldStressConst<=0.\n" << nl;
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// --- helper
Foam::mixtureViscosityModels::BinghamPlastic::YieldStressModel
Foam::mixtureViscosityModels::BinghamPlastic::parseYieldStressModel(const word& w)
{
    if (w == "constant") return YieldStressModel::constant;
    if (w == "powerLaw") return YieldStressModel::powerLaw;
    WarningInFunction << "Unknown yieldStressModel \"" << w
                      << "\". Falling back to powerLaw.\n";
    return YieldStressModel::powerLaw;
}

/*
Foam::tmp<Foam::volScalarField>
Foam::mixtureViscosityModels::BinghamPlastic::mu
(
    const volScalarField& muc
) const
{
    volScalarField tauy
    (
        yieldStressCoeff_
       *(
            pow
            (
                scalar(10),
                yieldStressExponent_
               *(max(alpha_, scalar(0)) + yieldStressOffset_)
            )
          - pow
            (
                scalar(10),
                yieldStressExponent_*yieldStressOffset_
            )
        )
    );

    volScalarField mup(plastic::mu(muc));

    dimensionedScalar tauySmall("tauySmall", tauy.dimensions(), SMALL);

    return min
    (
        tauy
       /(
            sqrt(2.0)*mag(symm(fvc::grad(U_)))
          + 1.0e-4*(tauy + tauySmall)/mup
        )
      + mup,
        muMax_
    );
}
*/

Foam::tmp<Foam::volScalarField>
Foam::mixtureViscosityModels::BinghamPlastic::mu
(
    const volScalarField& muc
) const
{

    // --- tauy
    tmp<volScalarField> ttauy;
    if (yieldStressModel_ == YieldStressModel::powerLaw)
    {
        // ty = A*(10^(E*(alpha+C)) - 10^(E*C)), alpha cut to >=0
        ttauy = yieldStressCoeff_
               *(
                    pow(scalar(10), yieldStressExponent_*(max(alpha_, scalar(0)) + yieldStressOffset_))
                  - pow(scalar(10), yieldStressExponent_*yieldStressOffset_)
                );
    }
    else // constant
    {
        tmp<volScalarField> tmask = pos(alpha_ - alphaThreshold_);
        ttauy = yieldStressConst_*tmask;
    }
    
    volScalarField& tauy = ttauy.ref();

    volScalarField mup(plastic::mu(muc));
    // force mu to range [muMin_, muMax_]
    // Clamp internal field
    forAll(mup, celli)
    {
        if (mup[celli] > muMax_.value())
        {
            mup[celli] = muMax_.value();
        }
        else if (mup[celli] < muMin_.value())
        {
            mup[celli] = muMin_.value();
        }
    }

    // Clamp boundary field
    forAll(mup.boundaryFieldRef(), patchi)
    {
        fvPatchField<scalar>& patchField = mup.boundaryFieldRef()[patchi];

        forAll(patchField, facei)
        {
            if (patchField[facei] > muMax_.value())
            {
                patchField[facei] = muMax_.value();
            }
            else if (patchField[facei] < muMin_.value())
            {
                patchField[facei] = muMin_.value();
            }
        }
    }

    // --- Debug: report mup BEFORE local guarding
    dimensionedScalar mupMinLocal = min(mup);
    dimensionedScalar mupMaxLocal = max(mup);

    dimensionedScalar tauySmall("tauySmall", tauy.dimensions(), SMALL);
    
    volScalarField denom = sqrt(2.0)*mag(symm(fvc::grad(U_))) + 1.0e-4*(tauy + tauySmall)/mup;
    
    // limit denom
    const dimensionedScalar denomFloor("denomFloor", denom.dimensions(), scalar(1e-12));
    forAll(denom, celli)
    {
        if (denom[celli] < denomFloor.value())
        {
            denom[celli] = denomFloor.value();
        }
    }

    forAll(denom.boundaryFieldRef(), patchi)
    {
        fvPatchField<scalar>& pField = denom.boundaryFieldRef()[patchi];
        forAll(pField, facei)
        {
            if (pField[facei] < denomFloor.value())
            {
                pField[facei] = denomFloor.value();
            }
        }
    }
    dimensionedScalar denomMinLocal = min(denom);

    return min(tauy/denom + mup, muMax_);
}

bool Foam::mixtureViscosityModels::BinghamPlastic::read
(
    const dictionary& viscosityProperties
)
{
    plastic::read(viscosityProperties);

    //plasticCoeffs_.readEntry("BinghamCoeff", yieldStressCoeff_);
    //plasticCoeffs_.readEntry("BinghamExponent", yieldStressExponent_);
    //plasticCoeffs_.readEntry("BinghamOffset", yieldStressOffset_);

    return true;
}


// ************************************************************************* //
