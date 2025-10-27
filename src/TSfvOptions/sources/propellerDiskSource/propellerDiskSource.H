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
    Foam::fv::propellerDiskSource

Group
    grpFvOptionsSources

Description
    Applies cell-based momentum sources on velocity (i.e. \c U)
    within a specified cylindrical region to approximate the mean
    effects of propeller forces. The propeller forces are calculated
    by using Blade Element Momentum Theory (BEMT). This source is 
    developed by TechnoStar Co.LTD and is confidential. Because it
    was developed for modeling marine propeller originally, please be
    careful when using it for the other types of propeller
    (airplane, fan .etc)

Engineers/Developers:
    Nam H. Tran (Kei)
    Nghiep Ch. Nguyen (Yamanami)

    Sources applied to:
    \verbatim
      U         | Velocity    [m/s]
    \endverbatim

    Required fields:
    \verbatim
      U         | Velocity    [m/s]
    \endverbatim

Usage
    Minimal example by using \c constant/fvOptions:
    propellerDiskSource1
    {
        // Mandatory entries (unmodifiable)
        type            propellerDiskSource;

        // Mandatory entries (runtime modifiable)
        fields          (\<field1\> \<field2\> ... \<fieldN\>);
        rhoRef          1.0;
        rpm             5.5;
        nBlades         3;
        inletFlowType   local; //always use option local
        geometryMode    auto;  //always use mode auto
        URef            1.537;
        refDirection    (-1 0 0 );
        hubRatio	    0.18;
        correctByOpenWaterData yes;
        propellerControl yes;
        correctInflowFactorCoef 1.5;
        sixDOFSolverCoupling yes;

        virtualMesh
        {
            nCellCircumferential	10;
            nCellAxial		10;
        }

        BEMTSolver
        {
            eta
            {
                maxIter 1000;
                relax   0.8;
            }
            alpha
            {
                maxIter 1000;
                relax   0.8;
            }
        }

        propellerControlSettings
        {
            // see propellerControl.H for documentation
        }

        openWaterCorrection
        {
            correctTipInflowFactor yes;
            openWaterData
            (
                (	0.3	    0.2158	0.2552	0.4037	)
                (	0.35	0.1952	0.2359	0.4609	)
                (	0.4	    0.1746	0.2161	0.5144	)
                (	0.45	0.154	0.196	0.5627	)
                (	0.5	    0.1334	0.1758	0.6038	)
                (	0.55	0.1128	0.1556	0.6346	)
                (	0.6	    0.0919	0.1352	0.6491	)
            );
        }

        blade
        {
            // see bladeModel.H for documentation
        }

        profiles
        {
            profile1
            {
                type    lookup; // lookup || series
                ...
                // see lookupProfile.H or seriesProfile.H for documentation
            }
            profile2
            {
                ...
            }
        }

        // Conditional mandatory entries (runtime modifiable)

            // when inletFlowType=fixed
            inletVelocity    (1 0 0);

            // when inletFlowType=surfaceNormal
            inletNormalVelocity  5.0;

            // when geometryMode=auto
            pointAbove       (1 0 0);

            // when geometryMode=specified
            origin           (0 0 0);
            axis             (1 0 0);

        // Mandatory/Optional (inherited) entries
        ...
    }

    where the entries mean:
    \table
      Property   | Description                          | Type  | Reqd | Dflt
      type       | Type name: propellerDiskSource       | word  | yes  | -
      fields     | Names of operand fields              | wordList | yes | -
      rhoRef     | Reference density for incompressible case | scalar | yes | -
      rpm        | Rotational speed [rad/s]             | scalar | yes | -
      nBlades    | Number of rotor blades               | label | yes  | -
      refDirection | Reference direction used as reference <!--
                 --> for psi angle                      | vector | yes | -
      inletFlowType | Inlet flow type specification, must use <!--
                 --> option local                       | word | yes | -
      geometryMode  | Geometry mode specification, must use <!--
                 --> auto                               | word  | yes  | -
      pointAbove  | Correct the axis direction using a point <!--
                  --> above the rotor                   | vector | cndtnl | -
      origin | Origin of the specified coordinate system | vector | cndtnl | -
      axis   | Axis of the specified coordinate system   | vector | cndtnl | -
      blade      | Blade properties                | dictionary | yes  | -
    \endtable

    The inherited entries are elaborated in:
     - \link fvOption.H \endlink
     - \link cellSetOption.H \endlink
     - \link trimModel.H \endlink
     - \link bladeModel.H \endlink
     - \link TSprofileModel.H \endlink

    Options for the \c inletFlowType entry:
    \verbatim
      fixed    | Use a specified velocity
      local    | Use local flow conditions
      surfaceNormal | Use a specified normal velocity (positive towards rotor)
    \endverbatim

    Options for the \c geometryMode entry:
    \verbatim
      auto      | Determine rotor coordinate system from selected cells
      specified | Use a specified coordinate system
    \endverbatim

    Options for the \c trimModel entry:
    \verbatim
      fixed       | Fixed blade/angle characteristics
      targetForce | Target thrust/torque by using time-variant blade characs.
    \endverbatim

Note
  - The entry \c rpm is positive anti-clockwise
    when looking along -ve lift direction.

See also
  - Foam::trimModel
  - Foam::bladeModel
  - Foam::lookupProfile
  - Foam::seriesProfile

SourceFiles
    propellerDiskSource.C
    propellerDiskSourceTemplates.C

\*---------------------------------------------------------------------------*/

#ifndef propellerDiskSource_H
#define propellerDiskSource_H

#include "cellSetOption.H"
#include "cylindricalCS.H"
#include "Enum.H"
#include "bladeModel.H"
#include "TSprofileModelList.H"
#include "volFieldsFwd.H"
#include "sixDOFCoupler.H"
#include "propellerControl.H"
#include <vector>
#include "propellerPost.H"
#include "wakeCalibrator.H"
#include "writeFile.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fv
{

/*---------------------------------------------------------------------------*\
                      Class propellerDiskSource Declaration
\*---------------------------------------------------------------------------*/

class propellerDiskSource
:
    public fv::cellSetOption,
    public functionObjects::writeFile
    //public regIOobject
{
public:

    // Public Enumerations

        //- Options for the geometry type specification
        enum geometryModeType
        {
            gmAuto,
            gmSpecified
        };

        //- Names for geometryModeType
        static const Enum<geometryModeType> geometryModeTypeNames_;

        //- Options for the inlet flow type specification
        enum inletFlowType
        {
            ifFixed,
            ifSurfaceNormal,
            ifLocal
        };

        //- Names for inletFlowType
        static const Enum<inletFlowType> inletFlowTypeNames_;


protected:

    // Helper structures to encapsulate flap and trim data
    // Note: all input in degrees (converted to radians internally)

        struct flapData
        {
            scalar beta0;   // coning angle
            scalar beta1c;  // lateral flapping coeff (cos coeff)
            scalar beta2s;  // longitudinal flapping coeff (sin coeff)
        };


    // Protected Data

        //- Reference density for incompressible case
        scalar rhoRef_;

        //- Rotational speed [rad/s]
        //  Positive anti-clockwise when looking along -ve lift direction
        scalar omega_;

        //- Number of blades
        label nBlades_;

        //- Inlet flow type
        inletFlowType inletFlow_;

        //- Inlet velocity for specified inflow
        vector inletVelocity_;

        //- Blade flap coefficients [rad/s]
        flapData flap_;

        //- Cell centre positions in local rotor frame
        //  (Cylindrical r-theta-z)
        List<point> x_;

        //- Rotation tensor for flap angle
        List<tensor> Rcone_;

        //- Area [m2]
        List<scalar> area_;

        //- Rotor local cylindrical coordinate system (r-theta-z)
        coordSystem::cylindrical coordSys_;

        //- Cached rotation tensors for cylindrical coordinates
        autoPtr<tensorField> Rcyl_;

        //- Maximum radius
        scalar rMax_;

        //- Blade data
        bladeModel blade_;

        //- Profile data
        TSprofileModelList profiles_;

        //- Reference velocity
        scalar URef_;

        //- Virtual mesh
        label nCellCircum_;
        label nCellAxial_;

        //- Radius interval
        scalar dr_;

        //- Propeller diameter and hub ratio
        scalar propDiameter_;
        scalar hubRatio_;
        scalar hubDiameter_;

        //- Distribution of cells to the annulis of virtual mesh
        labelList nCellsInAnnuli_;                      //number of cells in each annuli
        labelList nTotalCellsInAnnuli_;                 //number of cells in each annuli of all processors (use in parallel calculation)
        labelList annuOfCell_;                          //to find which annuli a cell is in
        std::vector<std::vector<label>> cellInAnnu_;    //to find which cells in an annuli
        std::vector<std::vector<label>> localCellInAnnu_;    //to find which cells (local id) in an annuli

        //- Geometry parameter lists
        //-     List of pitch at all annuli
        List<scalar> pitch_;
        //-     List of chord at all annuli
        List<scalar> chord_;
        //-     List of 1st airfoil
        labelList airfoil1_;
        //-     List of 2nd airfoil
        labelList airfoil2_;
        //-     List of interpolation coefficient
        List<scalar> invDr_;
        
        //- Wake fraction list
        List<scalar> wT_;

        //- Axial flow factor list
        List<scalar> a_;

        //- Circumferential flow factor list
        List<scalar> b_;

        //- Angle of attack list
        List<scalar> alpha_;

        //- CD list of all annuli
        List<scalar> cDList_;

        //- CL list of all annuli`
        List<scalar> cLList_;

        //- List of thrust coefficient of all annuli
        List<scalar> kTList_;

        //- List of torque coefficient of all annuli
        List<scalar> kQList_;

        //- List of efficiency coefficient of all annuli
        List<scalar> etaList_;

        //- List of nondimendinal radius of all annuli
        List<scalar> xList_;

        //- List of volume of all annuli
        List<scalar> VAnnuList_;

        //- List of axial force density of all annuli
        List<scalar> fAxialDens_;

        //- List of tangential force density of all annuli
        List<scalar> fTangDens_;

        //- Blade element theory solver settings
        label maxAoALoopIter_;
        label maxEtaLoopIter_;
        scalar AoARelax_;
        scalar etaRelax_;
        scalar etaTol_;
        scalar AoATol_;

        //- Current J
        scalar J_;

        //- List J
        List<scalar> JList_;

        //- Propeller characteristics
        //- Average J over the disk
        scalar JAver_;

        scalar KT_;
        scalar KQ_;
        scalar eta_;

        scalar T_;
        scalar Q_;
        scalar P_; //power
        scalar wTAver_; //average wake factor


        //- Six DOF coupling
        sixDOFCoupler coupler_;

        //- Propeller speed controller
        propellerControl propellerCtrl_;

        //- Scales table
        bool bDynamicScale_;

        List<scalar> jSList_;
        List<scalar> clSList_;
        List<scalar> cdSList_;
        List<scalar> cSList_;
        List<scalar> pSList_;

        //- Scale ratio of CL, CD, chord, and pitch
        scalar clS_;
        scalar cdS_;
        scalar cS_;
        scalar pS_;

        //- Correct by experiment data
        bool bCorrectByExp_;
        List<scalar> jExpList_;
        List<scalar> kTExpList_;
        List<scalar> kQExpList_;
        List<scalar> etaExpList_;

        scalar KTExp_;
        scalar KQExp_;
        scalar etaExp_;

        //- Correct UCell
        scalar UCorrCoef_;
        List<scalar> weightUCorr_;

        //- Correct axial inflow factor at propeller tip
        bool bCorrectTipA_;
        const scalar correctTipRange_ = 0.8;

        //- Write result
        bool bWriteResult_;
        label nMaximumOuterCorrector_;
        scalar currentTime_;
        label pimpleCounter_;
        scalar writeInterval_; 

        //- Active time
        scalar activeTime_;

        //- Correct U at disk
            bool bUCorr_;

            // Probing distance
            scalar probDis_;

            // List of probe cells
            List<label> probeCellsF_;
            List<label> probeCellsA_;

            // Interpolation coefficient of all cellzone's cells
            //std::vector<std::vector<scalar>> UInverseWeight_;

            // List probe coordinates
            //List<point> probeCoordsF_;
            //List<point> probeCoordsA_;

            // List processor rank
            //List<label> procRank_;

            // List processor rank where cell A and cell F are found
            List<label> procRankFoundF_;
            List<label> procRankFoundA_;

        //- Correct axial flow factor a
            const scalar aMax_ = 4;

        //- Smooth inflow factor
            bool bSmootha_;
			
		//- Reset model at specific times
		List<scalar> resetTimesList_;
		label resetCounter_;
		List<bool> resetTimesCheck_;

        //- Post-processing
        propellerPost postObj_;

        //- Open Water calibrator
        wakeCalibrator calibrator_;

    // Protected Member Functions

        //- Write header
        void writeFileHeader(Ostream& os);

        //- Check data
        void checkData();

        //- Set the face areas per cell, and optionally correct the rotor axis
        void setFaceArea(vector& axis, const bool correct);

        //- Create the coordinate system
        void createCoordinateSystem();

        //- Construct geometry
        void constructGeometry();

        //- Return the inlet flow field
        tmp<vectorField> inflowVelocity(const volVectorField& U) const;

        //- Helper function to write rotor values
        template<class Type>
        void writeField
        (
            const word& name,
            const List<Type>& values,
            const bool writeNow = false
        ) const;

public:

    //- Runtime type information
    TypeName("propellerDisk");


    // Constructors

        //- Construct from components
        propellerDiskSource
        (
            const word& name,
            const word& modelType,
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- No copy construct
        propellerDiskSource(const propellerDiskSource&) = delete;

        //- No copy assignment
        void operator=(const propellerDiskSource&) = delete;


    //- Destructor
    virtual ~propellerDiskSource() = default;


    // Member Functions

        // Access

            //- Return the reference density for incompressible case
            inline scalar rhoRef() const;

            //- Return the rotational speed [rad/s]
            //  Positive anti-clockwise when looking along -ve lift direction
            inline scalar omega() const;

            //- Return the cell centre positions in local rotor frame
            //  (Cylindrical r-theta-z)
            inline const List<point>& x() const;

            //- Return the rotor coordinate system (r-theta-z)
            inline const coordSystem::cylindrical& coordSys() const;


        // Evaluation

            //- Calculate forces
            template<class RhoFieldType>
            void calculate
            (
                const RhoFieldType& rho,
                const vectorField& U,
                vectorField& force,
                const bool divideVolume = true,
                const bool output = true
            );


        // Source term addition

            //- Add explicit contribution to momentum equation
            virtual void addSup
            (
                fvMatrix<vector>& eqn,
                const label fieldi
            );

            //- Add explicit contribution to compressible momentum equation
            virtual void addSup
            (
                const volScalarField& rho,
                fvMatrix<vector>& eqn,
                const label fieldi
            );


        // IO

            //- Read source dictionary
            virtual bool read(const dictionary& dict);

            //- Read dynamic scale dictionary
            virtual void readDynamicScaleDict(const dictionary& dict);

            //- Read Open water correction dictionary
            virtual void readOpenWaterCorrectionDict(const dictionary& dict);

            //- Read write result option
            virtual void readWriteOption(const dictionary& dict);

            //- Write results
            void writeResults();

        // Blade Element Momentum Theory

            //- Resize necessary lists
            virtual void resizeLists();

            //- Distribute cell to annuli
            virtual void distributeCellsToVirtualAnnuli();

            //- Sort cell base on theta increament
            virtual void sortCellsByAngle(); 

            //- Interpolate annuli parameters at each annuli
            virtual void interpolateAnnuliParams();

            //- Calculate non-dimensional radius of each annuli
            virtual void createNondimRList();

            //- Calculate volume of each annuli
            virtual void calcAnnuliVolume();

            //- Calculate wake fraction on each annuli
            virtual void calcWT
            (
                const vectorField& U
            );

            virtual scalar GoldsteinFactor
            (
                scalar x,
                scalar phi
            )
            const;

            //- Set current J
            virtual void setJ(scalar J);

            //- Interpolate alpha and CD at an annuli by a given CL
            virtual void interpolateByCL
            (
                label nAnnu,
                scalar Cl,
                scalar& alpha,  //return value
                scalar& Cd      //return value
            ) const;

            //- Relax
            virtual scalar relax(scalar xNew, scalar xOld, scalar relax);

            //- Calculate integral using trapezoidal rule
            virtual scalar trapezoidal(const List<scalar> &x, const List<scalar> &y);

            //- Loop to solve alpha
            virtual void alphaLoop
            (
                label nAnnu,
                scalar initAlpha,
                scalar x,
                scalar tanPsi,
                scalar theta
            );

            //- Loop to solve eta
            virtual void etaLoop
            (
                label nAnnu,
                scalar etai,
                scalar x,
                scalar tanPsi,
                scalar phi
            );

            //- Solve propeller using BEMT
            virtual void solvePropeller();

            //- Calculate average of a list
            Foam::scalar averageList
            (
                const List<scalar> &input
            );

            //- Calculate average J over the disk
            virtual void calcAverageJ();

        // Additional models

            //- 6DOF coupling
            virtual void apply6DOFCoupling();

            //- Propeller control
            virtual void applyPropellerControl(scalar thrustEff);

            //- Open water calibrator
            virtual void applyCalibrator();

        // Propeller dynamic scales
            
            //- Apply scale ratios
            virtual void applyScalesRatios();

            //- Taken from lookupProfile.C
            void interpolateWeights
            (
                const scalar& xIn,
                const List<scalar>& values,
                label& i1,
                label& i2,
                scalar& ddx
            ) const;

        // Correct by experiment data

            //- Lookup experiment data by J
            virtual void lookupExpData(scalar J);

            //- Correct results
            virtual void correctByExpData();

        // Limit inflow factor at tip

            //- Lookup inflow factor at nondimension radius x
            Foam::scalar lookupAtX
            (
                const scalar& xIn,
                const List<scalar>& values,
                const List<scalar>& yValues
            );

            virtual void correctTipInflowFactor();

            virtual void correctTipWT();

        // Limit Ucell to calculate wake factor
            
            //- Generate list of neighbor cell and calculate interpolation coefficients
            void genListProbeCells();

            //- Read weights of UCorr polynomial
            void readUCellCorrWeight(const dictionary& dict);

            //- Limit Ucell
            Foam::scalar limitUCell
            (
                const label lCellId,    //local cell id
                const label cellId,     //global cell id
                const vectorField& U    //field U
            );

            void calcUCorrectCoef();

        // Limit axial flow factor

            void limita(Foam::label nAnnu, Foam::scalar &a);

            void smoothList(List<scalar> &inputList, Foam::label windowSize);

            void smoothInflowFactor();
			
		// Reset model
		
			void resetModel();

        // Functions to return data to monitor function object
            
            Foam::scalar getRPM() const;

            Foam::scalar getRelativeJ() const;

            Foam::scalar getWT() const;

            Foam::scalar getThurst() const;

            Foam::scalar getThurstCoeff() const;

            Foam::scalar getTorque() const;

            Foam::scalar getTorqueCoeff() const;

            Foam::scalar getPower() const;

            Foam::scalar getEfficiency() const;

            Foam::scalar diameter() const;

            coordSystem::cylindrical coordinateSys() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "propellerDiskSourceI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "propellerDiskSourceTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //