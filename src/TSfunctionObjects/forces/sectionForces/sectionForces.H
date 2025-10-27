/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2015-2023 OpenCFD Ltd.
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
    Foam::functionObjects::sectionForces

Group
    grpForcesFunctionObjects

Description
    Computes forces and moments over a given list of patches by integrating
    pressure and viscous forces and moments, and optionally resistance forces
    and moments from porous zones.

    Forces and moments are output in their total and constituent components:
    - total forces and moments
    - pressure contributions
    - viscous contributions
    - porous resistance contributions (optional)

    Forces and moments can be computed and output in:
    - the global Cartesian coordinate system (default)
    - a user-defined Cartesian coordinate system

    Operands:
    \table
      Operand       | Type           | Location
      input         | -              | -
      output file   | dat            | postProcessing/\<FO\>/\<time\>/\<file\>s
      output field  | volVectorField | \<time\>/\<outField\>s
    \endtable

    where \c \<file\>s:
    \verbatim
      force.dat        | Forces
      moment.dat       | Moments
    \endverbatim

    where \c \<outField\>s:
    \verbatim
      <namePrefix>:force   | Force field
      <namePrefix>:moment  | Moment field
    \endverbatim

Usage
    Minimal example by using \c system/controlDict.functions:
    \verbatim
    <namePrefix>
    {
        // Mandatory entries
        type                sectionForces;
        libs                (forces);
        patches             (<wordRes>);

        // Optional entries
        directForceDensity  <bool>;
        porosity            <bool>;
        writeFields         <bool>;
        useNamePrefix       <bool>;

        // Conditional mandatory entries

            // if directForceDensity == true
            fD              <word>;


            // Cartesian coordinate system specification when
            // evaluating forces and moments, either of the below

            // Define the centre of rotation
            // with implicit directions e1=(1 0 0) and e3=(0 0 1)
            CofR                (0 0 0); // Centre of rotation

            // Define local coordinate system by origin + axes
            origin              (0 0 0);
            e1                  (1 0 0);
            e3                  (0 0 1); // (e1, e2) or (e2, e3) or (e3, e1)

            // General coordinate system specification (always cartesian)
            coordinateSystem
            {
                origin          (0 0 0);
                rotation
                {
                    type        axes;
                    e3          (0 0 1);
                    e1          (1 0 0); // (e1, e2) or (e2, e3) or (e3, e1)
                }
            }

        // Conditional optional entries

            // if directForceDensity == false
            p               <word>;
            U               <word>;
            rho             <word>;
            rhoInf          <scalar>; // enabled if rho=rhoInf
            pRef            <scalar>;

        // Inherited entries
        ...
    }
    \endverbatim

    where the entries mean:
    \table
      Property   | Description               | Type | Reqd    | Deflt
      type       | Type name: sectionForces         | word | yes     | -
      libs       | Library name: forces      | word | yes     | -
      patches    | Names of operand patches  | wordRes | yes  | -
      directForceDensity | Flag to directly supply force density <!--
                 -->                         | bool | no      | false
      porosity   | Flag to include porosity contributions | bool | no | false
      writeFields | Flag to write force and moment fields | bool | no | false
      useNamePrefix | Flag to include prefix for field names | bool | no | false
      coordinateSystem | Coordinate system specifier | dictionary | cndtnl | -
      CofR    | Centre of rotation          | vector | cndtnl   | -
      origin  | Origin of coordinate system | vector | cndtnl   | -
      e3      | e3 coordinate axis          | vector | cndtnl   | -
      e1      | e1 coordinate axis          | vector | cndtnl   | -
      fD      | Name of force density field | word   | cndtnl   | -
      p       | Name of pressure field      | word   | cndtnl   | p
      U       | Name of velocity field      | word   | cndtnl   | U
      rho     | Name of density field       | word   | cndtnl   | rho
      rhoInf  | Value of reference density  | scalar | cndtnl   | -
      pRef    | Value of reference pressure | scalar | cndtnl   | 0
    \endtable

    The inherited entries are elaborated in:
      - \link functionObject.H \endlink
      - \link writeFile.H \endlink
      - \link coordinateSystem.H \endlink

Note
  - For incompressible cases, set \c rho to \c rhoInf.
    You will then be required to provide a \c rhoInf
    value corresponding to the constant freestream density.
  - \c writeControl and \c writeInterval entries of function
    object do control when to output force and moment files and fields.
  - If a \c coordinateSystem entry exists, it is taken in favour of \c CofR.

SourceFiles
    sectionForces.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_functionObjects_sectionForces_H
#define Foam_functionObjects_sectionForces_H

#include "fvMeshFunctionObject.H"
#include "writeFile.H"
#include "coordinateSystem.H"
#include "volFieldsFwd.H"
#include "plane.H"
#include "sixDOFCoupler.H"
#include "cartesianCS.H"
#include <vector>
#include "bendingMomentMonitor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                           Class sectionForces Declaration
\*---------------------------------------------------------------------------*/

class sectionForces
:
    public fvMeshFunctionObject,
    public writeFile
{
protected:

    // Protected Data

        //- Pressure, viscous and porous force per bin
        //List<vector> forceP_;
        //List<vector> forceV_;
        //List<vector> forceI_;

        //- Pressure, viscous and porous moment per bin
        //List<vector> momentP_;
        //List<vector> momentV_;
        //List<vector> momentI_;

        // Fields

            //- Sum of patch pressure forces
            vector sumPatchForcesP_;

            //- Sum of patch viscous forces
            vector sumPatchForcesV_;

            //- Sum of patch pressure moments
            vector sumPatchMomentsP_;

            //- Sum of patch viscous moments
            vector sumPatchMomentsV_;

            //- Sum of internal forces
            vector sumInternalForces_;

            //- Sum of internal moments
            vector sumInternalMoments_;


        // File streams

            //- File stream for forces
            autoPtr<OFstream> forceFilePtr_;

            //- File stream for moments
            autoPtr<OFstream> momentFilePtr_;

            //- File stream for bins
            //autoPtr<OFstream> binFilePtr_;


        // Read from dictionary

            //- Coordinate system used when evaluating forces and moments
            autoPtr<coordinateSystem> coordSysPtr_;

            //- Selected operand patches
            labelList patchIDs_;
            label nPatches_;

            //- Reference density needed for incompressible calculations
            scalar rhoRef_;

            //- Reference pressure
            scalar pRef_;

            //- Name of pressure field
            word pName_;

            //- Name of velocity field
            word UName_;

            //- Name of density field
            word rhoName_;

            //- Name of force density field
            word fDName_;

            //- Flag to directly supply force density
            bool directForceDensity_;

            //- Flag to include porosity effects
            bool porosity_;

            //- Flag to write force and moment fields
            bool writeFields_;

            //- Flag of initialisation (internal)
            bool initialised_;

            //- Six DOF coupling
            sixDOFCoupler coupler_;

                //- Is CofR the CoM of dynamic body?
                bool bIsBodyCoM_;

                //- Backup CofR
                point bkCofR_;

            // Force and moment on cross section

                bool crossSectionActive_;

                label nPlanes_;

                List<plane> planes_;

                // List of local coordinates system
                /*  e1: "normal" vector of plane, inputted from dict
                    e2: tangential axis, calculated from e1 and e3
                    e3: "tangent" vector of plane, inputted from dict
                */
                List<coordSystem::cartesian> localCoordSystem_;

                List<word> planeNames_;

                List<bool> bWriteSecData_;

                //- Plane equation coefficients
                List<scalar> A_;
                List<scalar> B_;
                List<scalar> C_;
                List<scalar> D_;

                //- Distance between planes
                List<scalar> dPlanes_;

                //- Planes thickness
                List<scalar> tPlanes_;
                point startP_;
                point endP_;

                // Data of intersections
                List<List<List<label>>> intFaceIDs_;
                List<List<List<point>>> intMidPoints_;
                List<List<List<scalar>>> intLengths_;
                List<List<label>> numOfMidIntersecs_;            // number of intersections of each plane

                // Arrays contains gathered data at master processor
                List<List<List<point>>> gIntMidPoints_;

                // Forces and moments at all intersections
                List<List<List<vector>>> secForceP_;
                List<List<List<vector>>> secForceV_;
                List<List<List<vector>>> secForceI_;
                List<List<List<vector>>> secMomentP_;
                List<List<List<vector>>> secMomentV_;
                List<List<List<vector>>> secMomentI_;

                // Gathered forces and moments at all intersections
                List<List<List<vector>>> gSecForceP_;
                List<List<List<vector>>> gSecForceV_;
                List<List<List<vector>>> gSecForceI_;
                List<List<List<vector>>> gSecMomentP_;
                List<List<List<vector>>> gSecMomentV_;
                List<List<List<vector>>> gSecMomentI_;

                // Output pointers list
                List<autoPtr<OFstream>> planeMomentsPtrList_;
                List<autoPtr<OFstream>> planeForcesPtrList_;

                // Sum of section forces and moments

                    //- File stream for section forces
                    autoPtr<OFstream> secForceFilePtr_;

                    //- File stream for section moments
                    autoPtr<OFstream> secMomentFilePtr_;

                    List<vector> sumSectionForces_;
                    List<vector> sumSectionMoments_;

                // Shear forces and bending moments
                List<vector> shearForces_;
                List<vector> bendingMoments_;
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
                
                //- File stream for maximum bending log
                    autoPtr<OFstream> maxBendLogPtr_;

                Foam::bendingMomentMonitor bendingMonitor_;


    // Protected Member Functions

        //- Set the co-ordinate system from dictionary and axes names
        void setCoordinateSystem
        (
            const dictionary& dict,
            const word& e3Name = word::null,
            const word& e1Name = word::null
        );

        //- Return access to the force field
        volVectorField& force();

        //- Return access to the moment field
        volVectorField& moment();

        //- Initialise containers and fields
        void initialise();

        //- Reset containers and fields
        void reset();


    // Evaluation

        //- Return the effective stress (viscous + turbulent) for patch
        tmp<symmTensorField> devRhoReff
        (
            const tensorField& gradUp,
            const label patchi
        ) const;

        //- Return dynamic viscosity field
        tmp<volScalarField> mu() const;

        //- Return rho if specified otherwise rhoRef
        tmp<volScalarField> rho() const;

        //- Return rho if specified otherwise rhoRef for patch
        tmp<scalarField> rho(const label patchi) const;

        //- Return rhoRef if the pressure field is
        //- dynamic (i.e. p/rho), otherwise return 1
        scalar rho(const volScalarField& p) const;

        //- Add patch contributions to force and moment fields
        void addToPatchFields
        (
            const label patchi,
            const vectorField& Md,
            const vectorField& fP,
            const vectorField& fV
        );

        //- Add cell contributions to force and
        //- moment fields, and include porosity effects
        void addToInternalField
        (
            const labelList& cellIDs,
            const vectorField& Md,
            const vectorField& f
        );


    // I-O

        //- Create the integrated-data files
        void createIntegratedDataFiles();

        //- Write header for an integrated-data file
        void writeIntegratedDataFileHeader
        (
            const word& header,
            OFstream& os
        ) const;

        //- Write integrated data to files
        void writeIntegratedDataFiles();

        //- Write integrated data to a file
        void writeIntegratedDataFile
        (
            const vector& pres,
            const vector& vis,
            const vector& internal,
            OFstream& os
        ) const;

        //- Write data on sections to a file
        void writeSectionDataFile
        (
            label planeID,
            bool writeForce,
            OFstream& os
        ) const;

        //- Write integrated data to stream
        void logIntegratedData
        (
            const string& descriptor,
            const vector& pres,
            const vector& vis,
            const vector& internal
        ) const;

        //- Write header for data on the planes file
        void writeIntegratedDataOnPlaneFileHeader
        (
            const word& header,
            label planeID,
            OFstream& os
        ) const;

        //- Write header for an integrated-data on the sections file
        void writeIntegratedSectionsDataFileHeader
        (
            const word& header,
            OFstream& os
        ) const;

        //- Write integrated data on sections to a file
        void writeSectionIntegratedDataFile
        (
            bool writeForce,
            OFstream& os
        ) const;


public:

    //- Runtime type information
    TypeName("sectionForces");


    // Constructors

        //- Construct from Time and dictionary
        sectionForces
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict,
            const bool readFields = true
        );

        //- Construct from objectRegistry and dictionary
        sectionForces
        (
            const word& name,
            const objectRegistry& obr,
            const dictionary& dict,
            const bool readFields = true
        );

        //- No copy construct
        sectionForces(const sectionForces&) = delete;

        //- No copy assignment
        void operator=(const sectionForces&) = delete;


    //- Destructor
    virtual ~sectionForces() = default;


    // Member Functions

        //- Read the dictionary
        virtual bool read(const dictionary& dict);

        //- Calculate forces and moments
        virtual void calcForcesMoments();

        //- Calculate sectional integrated forces and moments
        virtual void calcSectionalIntegratedForcesMoments();

        //- Return the total force
        virtual vector forceEff() const;

        //- Return the total moment
        virtual vector momentEff() const;

        //- Execute the function object
        virtual bool execute();

        //- Accumulate bin data
        /*
        void applyBins
        (
            const vectorField& Md,
            const vectorField& fN,
            const vectorField& fT,
            const vectorField& fP,
            const vectorField& d
        );
        */

        //- Write to data files/fields and to streams
        virtual bool write();

        //- Write bins data
        //void writeBins();

        // Member functions to calculate forces and moments on cross sections
        void findPlaneEqn
        (
            const vector& p,
            const vector& n,
            scalar& A,
            scalar& B,
            scalar& C,
            scalar& D
        );

        //- Function to find intersection of a line section with a plane
        // Output
        //      0: No intersection.
        //      1: The line segment intersects the plane at one point, stored in I.
        //      2: The entire line segment lies on the plane.
        Foam::label intersectEdgeWithPlane
        (
            const point& P0,          // Start of the segment
            const point& P1,          // End of the segment
            const scalar A,           // Plane coefficients
            const scalar B,
            const scalar C,
            const scalar D,
            point& I                  // Intersection point (output)
        );

        //- Find intersections of patches with the planes
        void findIntersections();

        //- Print intersections to check
        void printIntersections(label n) const;

        //- Print intersections forces data to check
        void printIntersectionForces(label n) const;

        //- Resize arrays containing intesections data
        void resizeArrays(label nPlanes, label nPatches);

        //- Resize arrays containing forces and monents on sections
        void resizeSectionsForcesMomentsArrays(label nPlanes, label nPatches);

        //- Calculate forces and moments on sections
        void calcForcesMomentsOnSections
        (
            label patchiLocal,
            const vectorField& Md,
            const vectorField& fPPerUnitA,
            const vectorField& fVPerUnitA,
            const vectorField& fIPerUnitA
        );

        void resizeGatheredArrays();

        //- Function gathers 3D arrays
        void gather3DArray(List<List<List<vector>>>& input, List<List<List<vector>>>& gatheredArray);

        //- Update CoR with dynamic object
        void couplingCoRWithDynamicObject();

        //- Simpson rule to calculate integral
        Foam::scalar simpson(const List<scalar>& fx, const List<scalar>& x);

        //- Write header of bending moment log file
        void writeBendingMomentLogHeader
        (
            const word& header,
            OFstream& os
        ) const;

        //- Write values to bending moment log file
        void writeBendingMomentLog
        (
            OFstream& os
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
