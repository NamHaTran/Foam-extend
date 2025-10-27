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

#include "fixedHydrostaticPressureFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
fixedHydrostaticPressureFvPatchField<Type>::fixedHydrostaticPressureFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    fixedValueFvPatchField<Type>(p, iF),
    pRef_(0.0),
    rho_(1000.0),
    g_(vector(0, -9.81, 0))
{}

template<class Type>
fixedHydrostaticPressureFvPatchField<Type>::fixedHydrostaticPressureFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<Type>(p, iF, dict),
    pRef_(dict.lookupOrDefault<scalar>("pRef", 0.0)),
    rho_(dict.lookupOrDefault<scalar>("rho", 1000.0)),
    g_(dict.lookupOrDefault<vector>("g", vector(0, -9.81, 0)))
{
    this->updateCoeffs();
}

template<class Type>
fixedHydrostaticPressureFvPatchField<Type>::fixedHydrostaticPressureFvPatchField
(
    const fixedHydrostaticPressureFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<Type>(ptf, p, iF, mapper),
    pRef_(ptf.pRef_),
    rho_(ptf.rho_),
    g_(ptf.g_)
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::fixedHydrostaticPressureFvPatchField<Type>::updateCoeffs()
{
    if (this->updated()) return;

    const vectorField& fc = this->patch().patch().faceCentres();
    Field<Type>& field = *this;

    const label sz = this->size();
    field.setSize(sz);

    for (label i = 0; i < sz; ++i)
    {
        field[i] = pRef_ + rho_ * (g_ & fc[i]);
    }

    fixedValueFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void fixedHydrostaticPressureFvPatchField<Type>::write(Ostream& os) const
{
    fixedValueFvPatchField<Type>::write(os);
    os.writeKeyword("pRef") << pRef_ << token::END_STATEMENT << nl;
    os.writeKeyword("rho") << rho_ << token::END_STATEMENT << nl;
    os.writeKeyword("g") << g_ << token::END_STATEMENT << nl;
}

} // End namespace Foam

namespace Foam
{
    template class fixedHydrostaticPressureFvPatchField<scalar>;
}
// ************************************************************************* //
