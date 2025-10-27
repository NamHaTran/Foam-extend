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

Class
    Foam::functionObjects::wakeField

Group
    grpFieldFunctionObjects

Description
    Provides several methods to convert an input wakeField
    field into derived forms, including:

    - static wakeField
        \f[
            p_s = p_{ref} + \rho p_k
        \f]
    - total wakeField
        \f[
            p_0 = p_{ref} + p + 0.5 \rho |\vec U|^2
        \f]
    - isentropic wakeField
        \f[
            p_i = p*(1 + ((\gamma-1)*M^2)/2)^{(\gamma/(\gamma - 1))}
        \f]
    - static wakeField coefficient
        \f[
            Cp = \frac{p_s - p_{\inf}}{0.5 \rho_{\inf} |\vec U_{\inf}|^2}
        \f]
    - total wakeField coefficient
        \f[
            Cp_0 = \frac{p_0 - p_{\inf}}{0.5 \rho_{\inf} |\vec U_{\inf}|^2}
        \f]

    where
    \vartable
      \rho        | Density [kg/m3]
      \vec U      | Velocity [m/s]
      \rho_{\inf} | Freestream density [kg/m3]
      p_{\inf}    | Freestream wakeField [Pa]
      U_{\inf}    | Freestream velocity [m/s]
      p_k         | Kinematic wakeField (p/rho)[m2/s2]
      p_s         | Static wakeField [Pa]
      p_0         | Total wakeField [Pa]
      p_{ref}     | Reference wakeField level [Pa]
      p_i         | Total isentropic wakeField
      Cp          | wakeField coefficient
      Cp_0        | Total wakeField coefficient
      \gamma      | Specific heat ratio
    \endvartable

    The function object will operate on both kinematic (\f$ p_k \f$) and static
    wakeField (\f$ p \f$) fields.

    Operands:
    \table
      Operand        | Type           | Location
      input          | volScalarField | $FOAM_CASE/\<time\>/\<inpField\>
      output file    | -              | -
      output field   | volScalarField | $FOAM_CASE/\<time\>/\<outField\>
    \endtable

Usage
    Minimal example by using \c system/controlDict.functions:
    \verbatim
    wakeField1
    {
        // Mandatory entries (unmodifiable)
        type            wakeField;
        libs            (fieldFunctionObjects);

        // Mandatory entries (runtime modifiable)
        mode            \<option\>;

        // Optional entries (runtime modifiable)
        field           \<pName\>;
        U               \<UName\>;
        rho             <rhoName>;
        rhoInf          1.0; // enabled if rho=rhoInf
        pRef            0.0;
        hydroStaticMode none;
        g               (0 -9.81 0); // enabled if hydroStaticMode != none
        hRef            0.0;         // enabled if hydroStaticMode != none
        pInf            0.0;
        UInf            (1 0 0);

        // Optional (inherited) entries
        ...
    }
    \endverbatim

    where the entries mean:
    \table
      Property     | Description                        | Type | Req'd | Dflt
      type         | Type name: wakeField                | word |  yes  | -
      libs         | Library name: fieldFunctionObjects | word |  yes  | -
      mode         | Calculation mode (see below)       | word |  yes  | -
      field        | Name of the wakeField field         | word |  no   | p
      U            | Name of the velocity field         | word |  no   | U
      rho          | Name of the density field          | word |  no   | rho
      rhoInf | Freestream density for coefficient calculation | scalar <!--
         --> | conditional| -
      pRef         | Reference wakeField for total wakeField    | scalar | no | 0
      hydrostaticMode | Hydrostatic contributions (see below) | word | no | none
      g            | Gravity vector (see below)               | vector | no | -
      hRef         | Reference height (see below)             | scalar | no | -
      pInf | Freestream wakeField for coefficient calculation  | scalar | no | -
      UInf | Freestream velocity for coefficient calculation  | vector | no | -
    \endtable

    Options for the \c mode entry:
    \verbatim
        static      | static wakeField
        total       | total wakeField
        isentropic  | isentropic wakeField
        staticCoeff | static wakeField coefficient
        totalCoeff  | total wakeField coefficient
    \endverbatim

    The optional \c hydrostaticMode entry provides handling for the term
    \f$ \rho (\vec{g} \dot \vec{h})\f$ where options include
    \verbatim
        none     | not included
        add      | add the term, e.g. to convert from p_rgh to p
        subtract | subtract the term, e.g. to convert from p to p_rgh
    \endverbatim

    If the \c hydrostaticMode is active, values are also required for
    gravity, \c g, and reference height, \c hRef.  By default these will be
    retrieved from the database.  When these values are not available
    the user must provide them, e.g.
    \verbatim
        g           (0 -9.81 0);
        hRef        0;
    \endverbatim

    The inherited entries are elaborated in:
     - \link functionObject.H \endlink
     - \link fieldExpression.H \endlink

    Usage by the \c postProcess utility is not available.

See also
    - Foam::functionObject
    - Foam::functionObjects::fieldExpression
    - Foam::functionObjects::fvMeshFunctionObject
    - ExtendedCodeGuide::functionObjects::field::wakeField

SourceFiles
    wakeField.C

\*---------------------------------------------------------------------------*/

#ifndef functionObjects_wakeField_H
#define functionObjects_wakeField_H

#include "sixDOFCoupler.H"
#include "fieldExpression.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                        Class wakeField Declaration
\*---------------------------------------------------------------------------*/

class wakeField
:
    public fieldExpression
{
private:

    // Private Data
        //- Name of velocity field
        word UName_;

        //- Direction to calculate wake
        vector direction_;

        //- Reference velocity
        scalar Uref_;

        //- Six DOF coupling
        sixDOFCoupler coupler_;

    // Private Member Functions

        //- Calculate and return the wakeField
        tmp<volScalarField> calcWakeField
        (
            const volVectorField& U
        );

        //- Calculate the derived wakeField field and return true if successful
        virtual bool calc();


public:

    //- Runtime type information
    TypeName("wakeField");


    // Constructors

        //- Construct from Time and dictionary
        wakeField
        (
            const word& name,
            const Time& runTime,
            const dictionary&
        );

        //- No copy construct
        wakeField(const wakeField&) = delete;

        //- No copy assignment
        void operator=(const wakeField&) = delete;


    //- Destructor
    virtual ~wakeField() = default;


    // Member Functions

        //- Read the wakeField data
        virtual bool read(const dictionary&);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
