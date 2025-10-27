/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "propellerDiskSource.H"
#include "volFields.H"
#include "unitConversion.H"
#include <cmath>

using namespace Foam::constant;

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class RhoFieldType>
void Foam::fv::propellerDiskSource::calculate
(
    const RhoFieldType& rho,
    const vectorField& U,
    vectorField& force,
    const bool divideVolume, //always true
    const bool output
)
{
    const scalarField& V = mesh_.V();

    // Logging info
    scalar AOAmin = GREAT;
    scalar AOAmax = -GREAT;
    scalar thrustEff = 0.0;
	scalar torqueEff = 0.0;
	scalar powerEff = 0.0;

    // Save thrust and torque (without density) to correct thrust and torque laterly
    scalar KTSum = 0.0;
    scalar KQSum = 0.0;

    // Cached position-dependent rotations available?
    const bool hasCache = bool(Rcyl_);

    // Update propeller attitude accoording to dynamic motion of the coupled object
    apply6DOFCoupling();

    // Calculate wake factor
    calcWT(U);

    // Solve propeller characteristics at all annuli
    solvePropeller();

    // Calculate UCorrectCoef used to correct Ucell
    calcUCorrectCoef();

    AOAmin = min(alpha_);
    AOAmax = max(alpha_);

    // Calculate force density at each annuli
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        if (VAnnuList_[nAnnu]>0)
        {
            const scalar r = xList_[nAnnu]*(0.5*propDiameter_);
            const scalar dx = dr_/(0.5*propDiameter_);

            //Note: kTList ouputted from solvePropeller() is dkT/dx, so dx must be multipled when calculate dkT
            fAxialDens_[nAnnu] = kTList_[nAnnu]*dx*pow(radsToRpm(omega_)/60,2)*pow(propDiameter_,4)/nTotalCellsInAnnuli_[nAnnu];
            fTangDens_[nAnnu] = kQList_[nAnnu]*dx*pow(radsToRpm(omega_)/60,2)*pow(propDiameter_,5)/(r*nTotalCellsInAnnuli_[nAnnu]);
        }
        else
        {
            fAxialDens_[nAnnu] = 0;
            fTangDens_[nAnnu] = 0;
        }
    }

    // Calculate thrust and torque at each cell and sum them to get the "CFD" values
    forAll(cells_, i)
    {
        //Find an annuli the cell is being in
        const label annu = annuOfCell_[i];
        //const label celli = cells_[i];

        if (area_[i] > ROOTVSMALL  && annu >= 0 && nTotalCellsInAnnuli_[annu] > 0)
		{           
            const scalar r = xList_[annu]*(0.5*propDiameter_);

            //Calculate real thrust and torque
            KTSum += fAxialDens_[annu]/(pow(radsToRpm(omega_)/60,2)*pow(propDiameter_,4));
            KQSum += fTangDens_[annu]*r/(pow(radsToRpm(omega_)/60,2)*pow(propDiameter_,5));
        }
    }

    // Calculate KT, KQ correction coefficients
    reduce(KTSum, sumOp<scalar>());
    reduce(KQSum, sumOp<scalar>());
    Pstream::scatter(KTSum);
    Pstream::scatter(KQSum);

    const scalar KTCoeff = KT_/KTSum;
    const scalar KQCoeff = KQ_/KQSum;

    // Calculate momentum source at each cell
    forAll(cells_, i)
    {
        const label celli = cells_[i];

        //Find an annuli the cell is being in
        const label annu = annuOfCell_[i];

        if (area_[i] > ROOTVSMALL  && annu >= 0 && nTotalCellsInAnnuli_[annu] > 0)
		{
            const scalar r = xList_[annu]*(0.5*propDiameter_);

            const tensor Rcyl =
            (
                hasCache
                ? (*Rcyl_)[i]
                : coordSys_.R(mesh_.C()[celli])
            );

            scalar fAxial = rho[celli]*fAxialDens_[annu]*KTCoeff;
            scalar fTang = rho[celli]*fTangDens_[annu]*KQCoeff;

            vector localForce = vector(0.0,-fTang,fAxial);

            //Transform force from local coning system into rotor cylindrical
            localForce = invTransform(Rcone_[i], localForce);

            //Transform force into global Cartesian coordinate system
            force[celli] = transform(Rcyl, localForce);

            //Divide force by volume
            if (divideVolume)
            {
                force[celli] /= V[celli];
            }

            //Calculate real thrust and torque
            thrustEff += rhoRef_*fAxial;
            torqueEff += rhoRef_*fTang*r;
            powerEff += rhoRef_*fTang*r*omega_;
        }
        else
        {
            force[celli]=vector(0.0, 0.0, 0.0);
        }
    }

    // Calculate average wake factor
    const scalar wTAver = trapezoidal(xList_, wT_)/(xList_[nCellAxial_-1]-xList_[0]);

    // Gather results from all processors
    reduce(AOAmin, minOp<scalar>());
    reduce(AOAmax, maxOp<scalar>());
    reduce(thrustEff, sumOp<scalar>());
    reduce(torqueEff, sumOp<scalar>());
    reduce(powerEff, sumOp<scalar>());
    
    // Store T, Q, P, wTAver in order to return to monitor function object
    T_ = thrustEff;
    Q_ = torqueEff;
    wTAver_ = wTAver;
    P_ = powerEff;

    if (output)
    {
        Info<< type() << " output:" << nl
            << "    min/max(AOA)                    = " << radToDeg(AOAmin) << ", "
            << radToDeg(AOAmax) << nl
            << "    Relative J                      = " << JAver_ << nl
            << "    U correction coef               = " << UCorrCoef_ << nl
            << "    Average wake factor             = " << wTAver_ << nl
            << "    Propeller thrust                = " << T_ << nl
            << "    Propeller thrust coefficient    = " << KT_ << nl
            << "    Propeller torque                = " << Q_ << nl
            << "    Propeller torque coefficient    = " << KQ_ << nl
            << "    Propeller power                 = " << P_ << nl
            << "    Propeller efficiency            = " << eta_ << endl;
    }

    // Write results
    writeResults();

    // Execute post objects
    if (postObj_.active())
    {
        postObj_.execute(coordSys_);
    }
    
    // Apply propeller control
    applyPropellerControl(thrustEff);

    // Apply Open water calibrator
    applyCalibrator();
}


template<class Type>
void Foam::fv::propellerDiskSource::writeField
(
    const word& name,
    const List<Type>& values,
    const bool writeNow
) const
{
    typedef GeometricField<Type, fvPatchField, volMesh> FieldType;

    if (mesh_.time().writeTime() || writeNow)
    {
        auto tfield = tmp<FieldType>::New
        (
            IOobject
            (
                name,
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensioned<Type>(dimless, Zero)
        );

        auto& field = tfield.ref().primitiveFieldRef();

        if (cells_.size() != values.size())
        {
            FatalErrorInFunction
                << abort(FatalError);
        }

        forAll(cells_, i)
        {
            const label celli = cells_[i];
            field[celli] = values[i];
        }

        tfield().write();
    }
}


// ************************************************************************* //
