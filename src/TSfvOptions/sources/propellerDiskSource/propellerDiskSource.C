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

#include "propellerDiskSource.H"
#include "propellerControl.H"
#include "addToRunTimeSelectionTable.H"
#include "fvMatrices.H"
#include "geometricOneField.H"
#include "syncTools.H"
#include "unitConversion.H"
#include <vector>
#include <algorithm>
#include <iterator>
#include <cmath>
#include "wakeCalibrator.H"

//Post processing
#include "propellerPost.H"

using namespace Foam::constant;

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

namespace Foam
{
    namespace fv
    {
        defineTypeNameAndDebug(propellerDiskSource, 0);
        addToRunTimeSelectionTable(option, propellerDiskSource, dictionary);
    }
}


const Foam::Enum
<
    Foam::fv::propellerDiskSource::geometryModeType
>
Foam::fv::propellerDiskSource::geometryModeTypeNames_
({
    { geometryModeType::gmAuto, "auto" },
    { geometryModeType::gmSpecified, "specified" },
});


const Foam::Enum
<
    Foam::fv::propellerDiskSource::inletFlowType
>
Foam::fv::propellerDiskSource::inletFlowTypeNames_
({
    { inletFlowType::ifFixed, "fixed" },
    { inletFlowType::ifSurfaceNormal, "surfaceNormal" },
    { inletFlowType::ifLocal, "local" },
});


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::fv::propellerDiskSource::writeFileHeader(Ostream& os)
{
    //writeHeader(os, "Propeller Parameters");
    writeCommented(os, "Time");
    writeTabbed(os, "RPM");
    writeTabbed(os, "relativeJ");
    writeTabbed(os, "Wake");
    writeTabbed(os, "Thrust");
    writeTabbed(os, "ThrustCoef");
    writeTabbed(os, "Torque");
    writeTabbed(os, "TorqueCoef");
    writeTabbed(os, "Power");
    writeTabbed(os, "Efficiency");
    writeTabbed(os, "Center");
    writeTabbed(os, "Axis");

    os  << endl;

    writtenHeader_ = true;
}

void Foam::fv::propellerDiskSource::checkData()
{
    // Set inflow type
    switch (selectionMode())
    {
        case smCellSet:
        case smCellZone:
        case smAll:
        {
            // Set the profile ID for each blade section
            profiles_.connectBlades(blade_.profileName(), blade_.profileID());
            switch (inletFlow_)
            {
                case ifFixed:
                {
                    coeffs_.readEntry("inletVelocity", inletVelocity_);
                    break;
                }
                case ifSurfaceNormal:
                {
                    scalar UIn(coeffs_.get<scalar>("inletNormalVelocity"));
                    inletVelocity_ = -coordSys_.e3()*UIn;
                    break;
                }
                case ifLocal:
                {
                    break;
                }
                default:
                {
                    FatalErrorInFunction
                        << "Unknown inlet velocity type" << abort(FatalError);
                }
            }

            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Source cannot be used with '"
                << selectionModeTypeNames_[selectionMode()]
                << "' mode.  Please use one of: " << nl
                << selectionModeTypeNames_[smCellSet] << nl
                << selectionModeTypeNames_[smCellZone] << nl
                << selectionModeTypeNames_[smAll]
                << exit(FatalError);
        }
    }
}


void Foam::fv::propellerDiskSource::setFaceArea(vector& axis, const bool correct)
{
    area_ = 0.0;

    static const scalar tol = 0.8;

    const label nInternalFaces = mesh_.nInternalFaces();
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const vectorField& Sf = mesh_.Sf();
    const scalarField& magSf = mesh_.magSf();

    vector n = Zero;

    // Calculate cell addressing for selected cells
    labelList cellAddr(mesh_.nCells(), -1);
    labelUIndList(cellAddr, cells_) = identity(cells_.size());
    labelList nbrFaceCellAddr(mesh_.nBoundaryFaces(), -1);
    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];

        if (pp.coupled())
        {
            forAll(pp, i)
            {
                label facei = pp.start() + i;
                label nbrFacei = facei - nInternalFaces;
                label own = mesh_.faceOwner()[facei];
                nbrFaceCellAddr[nbrFacei] = cellAddr[own];
            }
        }
    }

    // Correct for parallel running
    syncTools::swapBoundaryFaceList(mesh_, nbrFaceCellAddr);

    // Add internal field contributions
    for (label facei = 0; facei < nInternalFaces; facei++)
    {
        const label own = cellAddr[mesh_.faceOwner()[facei]];
        const label nbr = cellAddr[mesh_.faceNeighbour()[facei]];

        if ((own != -1) && (nbr == -1))
        {
            vector nf = Sf[facei]/magSf[facei];

            if ((nf & axis) > tol)
            {
                area_[own] += magSf[facei];
                n += Sf[facei];
            }
        }
        else if ((own == -1) && (nbr != -1))
        {
            vector nf = Sf[facei]/magSf[facei];

            if ((-nf & axis) > tol)
            {
                area_[nbr] += magSf[facei];
                n -= Sf[facei];
            }
        }
    }


    // Add boundary contributions
    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];
        const vectorField& Sfp = mesh_.Sf().boundaryField()[patchi];
        const scalarField& magSfp = mesh_.magSf().boundaryField()[patchi];

        if (pp.coupled())
        {
            forAll(pp, j)
            {
                const label facei = pp.start() + j;
                const label own = cellAddr[mesh_.faceOwner()[facei]];
                const label nbr = nbrFaceCellAddr[facei - nInternalFaces];
                const vector nf = Sfp[j]/magSfp[j];

                if ((own != -1) && (nbr == -1) && ((nf & axis) > tol))
                {
                    area_[own] += magSfp[j];
                    n += Sfp[j];
                }
            }
        }
        else
        {
            forAll(pp, j)
            {
                const label facei = pp.start() + j;
                const label own = cellAddr[mesh_.faceOwner()[facei]];
                const vector nf = Sfp[j]/magSfp[j];

                if ((own != -1) && ((nf & axis) > tol))
                {
                    area_[own] += magSfp[j];
                    n += Sfp[j];
                }
            }
        }
    }

    if (correct)
    {
        reduce(n, sumOp<vector>());
        axis = n/mag(n);
    }

    if (debug)
    {
        volScalarField area
        (
            IOobject
            (
                name_ + ":area",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar(dimArea, Zero)
        );
        UIndirectList<scalar>(area.primitiveField(), cells_) = area_;

        Info<< type() << ": " << name_ << " writing field " << area.name()
            << endl;

        area.write();
    }
}


void Foam::fv::propellerDiskSource::createCoordinateSystem()
{
    // Construct the local rotor coordinate system
    vector origin(Zero);
    vector axis(Zero);
    vector refDir(Zero);

    geometryModeType gm =
        geometryModeTypeNames_.get("geometryMode", coeffs_);

    switch (gm)
    {
        case gmAuto:
        {
            // Determine rotation origin (cell volume weighted)
            scalar sumV = 0.0;
            const scalarField& V = mesh_.V();
            const vectorField& C = mesh_.C();
            forAll(cells_, i)
            {
                const label celli = cells_[i];
                sumV += V[celli];
                origin += V[celli]*C[celli];
            }
            reduce(origin, sumOp<vector>());
            reduce(sumV, sumOp<scalar>());
            origin /= sumV;

            // Determine first radial vector
            vector dx1(Zero);
            scalar magR = -GREAT;
            forAll(cells_, i)
            {
                const label celli = cells_[i];
                vector test = C[celli] - origin;
                if (mag(test) > magR)
                {
                    dx1 = test;
                    magR = mag(test);
                }
            }
            reduce(dx1, maxMagSqrOp<vector>());
            magR = mag(dx1);

            // Determine second radial vector and cross to determine axis
            forAll(cells_, i)
            {
                const label celli = cells_[i];
                vector dx2 = C[celli] - origin;
                if (mag(dx2) > 0.5*magR)
                {
                    axis = dx1 ^ dx2;
                    if (mag(axis) > SMALL)
                    {
                        break;
                    }
                }
            }
            reduce(axis, maxMagSqrOp<vector>());
            axis.normalise();

            // Correct the axis direction using a point above the rotor
            {
                vector pointAbove(coeffs_.get<vector>("pointAbove"));
                vector dir = pointAbove - origin;
                dir.normalise();
                if ((dir & axis) < 0)
                {
                    axis *= -1.0;
                }
            }

            coeffs_.readEntry("refDirection", refDir);

            // Set the face areas and apply correction to calculated axis
            // e.g. if cellZone is more than a single layer in thickness
            setFaceArea(axis, true);

            break;
        }
        case gmSpecified:
        {
            coeffs_.readEntry("origin", origin);
            coeffs_.readEntry("axis", axis);
            coeffs_.readEntry("refDirection", refDir);

            setFaceArea(axis, false);

            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unknown geometryMode " << geometryModeTypeNames_[gm]
                << ". Available geometry modes include "
                << geometryModeTypeNames_
                << exit(FatalError);
        }
    }

    coordSys_ = coordSystem::cylindrical(origin, axis, refDir);

    const scalar sumArea = gSum(area_);
    propDiameter_ = Foam::sqrt(4.0*sumArea/mathematical::pi);

    // Read diameter from dict instead of calculating it from cellZone
    /*Note, this will ensure that the input rotor speed produces the advance ratio as expected*/
    propDiameter_ = coeffs_.get<scalar>("diameterRef");

    //Read hubRatio and calculate hub diameter
    coeffs_.readEntry("hubRatio", hubRatio_);
    hubDiameter_ = hubRatio_*propDiameter_;

    Info<< "    Rotor gometry:" << nl
        << "    - disk diameter = " << propDiameter_ << nl
        << "    - hub diameter  = " << hubDiameter_ << nl
        << "    - disk area     = " << sumArea << nl
        << "    - origin        = " << coordSys_.origin() << nl
        << "    - r-axis        = " << coordSys_.e1() << nl
        << "    - psi-axis      = " << coordSys_.e2() << nl
        << "    - z-axis        = " << coordSys_.e3() << endl;
}

void Foam::fv::propellerDiskSource::createNondimRList()
{
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        xList_[nAnnu] = (0.5*hubDiameter_ + (nAnnu+0.5)*dr_)/(0.5*propDiameter_);
    }
}

void Foam::fv::propellerDiskSource::calcAnnuliVolume()
{
    const scalarField& V = mesh_.V();
    forAll(cells_, i)
    {
        const label celli = cells_[i];

        //Find an annuli the cell is being in
        const label annu = annuOfCell_[i];

        if (area_[i] > ROOTVSMALL  && annu >= 0 && nTotalCellsInAnnuli_[annu] > 0)
		{
            VAnnuList_[annu] += V[celli];
        }
    }

    //Gather results from all processors
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        scalar procV(VAnnuList_[nAnnu]);
        VAnnuList_[nAnnu] = returnReduce(procV,sumOp<scalar>());
    }
}

void Foam::fv::propellerDiskSource::constructGeometry()
{
    const pointUIndList cc(mesh_.C(), cells_);

    // Optional: for later transform(), invTransform()
    /// Rcyl_.reset(coordSys_.R(cc).ptr());

    forAll(cells_, i)
    {
        if (area_[i] > ROOTVSMALL)
        {
            // Position in (planar) rotor coordinate system
            x_[i] = coordSys_.localPosition(cc[i]);

            // Cache max radius
            rMax_ = max(rMax_, x_[i].x());

            // Swept angle relative to rDir axis [radians] in range 0 -> 2*pi
            scalar psi = x_[i].y();

            // Blade flap angle [radians]
            scalar beta =
                flap_.beta0 - flap_.beta1c*cos(psi) - flap_.beta2s*sin(psi);

            // Determine rotation tensor to convert from planar system into the
            // rotor cone system
            scalar c = cos(beta);
            scalar s = sin(beta);
            Rcone_[i] = tensor(c, 0, -s, 0, 1, 0, s, 0, c);
        }
    }
}


Foam::tmp<Foam::vectorField> Foam::fv::propellerDiskSource::inflowVelocity
(
    const volVectorField& U
) const
{
    switch (inletFlow_)
    {
        case ifFixed:
        case ifSurfaceNormal:
        {
            return tmp<vectorField>::New(mesh_.nCells(), inletVelocity_);

            break;
        }
        case ifLocal:
        {
            return U.primitiveField();

            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unknown inlet flow specification" << abort(FatalError);
        }
    }

    return tmp<vectorField>::New(mesh_.nCells(), Zero);
}


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::fv::propellerDiskSource::propellerDiskSource
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::cellSetOption(name, modelType, dict, mesh),
    writeFile(mesh, name, typeName, dict, false),
    rhoRef_(1.0),
    omega_(0.0),
    nBlades_(0),
    inletFlow_(ifLocal),
    inletVelocity_(Zero),
    flap_(),
    x_(cells_.size(), Zero),
    Rcone_(cells_.size(), I),
    area_(cells_.size(), Zero),
    coordSys_(),
    rMax_(0.0),
    blade_(coeffs_.subDict("blade")),
    profiles_(coeffs_.subDict("profiles")),
    coupler_(coeffs_,mesh_),  //six DOF coupling
    propellerCtrl_(coeffs_,mesh_), //propeller speed controller
    postObj_(coeffs_,mesh_,cells_), //post object
    calibrator_(dict) //open water calibrator
{
    read(dict);
    //IOobject io(dict);
    //io.registerObject(true);
    //mesh.objectRegistry::store(this);
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fv::propellerDiskSource::addSup
(
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    volVectorField force
    (
        IOobject
        (
            name_ + ":propellerForce",
            mesh_.time().timeName(),
            mesh_
        ),
        mesh_,
        dimensionedVector(eqn.dimensions()/dimVolume, Zero)
    );

    force.registerObject(true);

    // Read the reference density for incompressible flow
    coeffs_.readEntry("rhoRef", rhoRef_);

    const vectorField Uin(inflowVelocity(eqn.psi()));

    if (mesh_.time().value() >= activeTime_)
    {
		//Reset model if necessary
		resetModel();
		
        calculate(geometricOneField(), Uin, force);
    }

    // Add source to rhs of eqn
    eqn -= force;

    if (mesh_.time().writeTime())
    {
        force.write();
    }
}


void Foam::fv::propellerDiskSource::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    volVectorField force
    (
        IOobject
        (
            name_ + ":propellerForce",
            mesh_.time().timeName(),
            mesh_
        ),
        mesh_,
        dimensionedVector(eqn.dimensions()/dimVolume, Zero)
    );

    const vectorField Uin(inflowVelocity(eqn.psi()));

    if (mesh_.time().value() >= activeTime_)
    {
		//Reset model if necessary
		resetModel();
		
        calculate(rho, Uin, force);
    }

    // Add source to rhs of eqn
    eqn -= force;

    if (mesh_.time().writeTime())
    {
        force.write();
    }
}


bool Foam::fv::propellerDiskSource::read(const dictionary& dict)
{
    if (fv::cellSetOption::read(dict))
    {
        coeffs_.readEntry("fields", fieldNames_);
        fv::option::resetApplied();

        // Read coordinate system/geometry invariant properties
        omega_ = rpmToRads(coeffs_.get<scalar>("rpm"));

        // Confirm rpm in case propellerControl is activated
        if (propellerCtrl_.active())
        {
            omega_ = rpmToRads(propellerCtrl_.readPropSpeed(coeffs_,mesh_));
        }

        coeffs_.readEntry("nBlades", nBlades_);

        inletFlowTypeNames_.readEntry("inletFlowType", coeffs_, inletFlow_);

        // For propeller, all flap angles are 0
        flap_.beta0 = 0;
        flap_.beta1c = 0;
        flap_.beta2s = 0;


        // Create coordinate system
        createCoordinateSystem();

        // Read coordinate system dependent properties
        checkData();

        constructGeometry();

        if (debug)
        {
            writeField("faceArea", area_, true);
        }

        //Read reference velocity
        coeffs_.readEntry("URef", URef_);
		
		//Read reset times list
		if (dict.found("resetTimesList"))
        {
			resetTimesList_ = dict.lookup("resetTimesList");
			
			Info<< endl << "    Model will be reset at " << resetTimesList_ << endl;
			
			resetTimesCheck_.resize(resetTimesList_.size(), false);
		}
			//Initial reset counter
			resetCounter_ = 0;

        //Read virtual mesh settings
        const dictionary& virtualMeshDict
        (
            dict.subDict("virtualMesh")
        );

        nCellCircum_=readLabel(virtualMeshDict.lookup
        (
            "nCellCircumferential"
        ));

        nCellAxial_=readLabel(virtualMeshDict.lookup
        (
            "nCellAxial"
        ));

        //Output virtual mesh information
        Info<< endl << "    Virtual mesh parameters:" << nl
            << "    - nCell in circumferential direction = " << nCellCircum_ << nl
            << "    - nCell in axial direction           = " << nCellAxial_ << endl << endl;

        //Calculate dr_
        dr_ = 0.5*(propDiameter_-hubDiameter_)/nCellAxial_;

        //Read BEMT solver settings
        const dictionary& BEMTSolverDict
        (
            dict.subDict("BEMTSolver")
        );

        //- Read eta settings
        const dictionary& etaDict
        (
            BEMTSolverDict.subDict("eta")
        );

        maxEtaLoopIter_=readLabel(etaDict.lookup
        (
            "maxIter"
        ));

        etaRelax_=readScalar(etaDict.lookup
        (
            "relax"
        ));

        etaTol_=etaDict.lookupOrDefault
        (
            "tolerance",
            1e-6
        );

        //- Read alpha settings
        const dictionary& alphaDict
        (
            BEMTSolverDict.subDict("alpha")
        );

        maxAoALoopIter_=readLabel(alphaDict.lookup
        (
            "maxIter"
        ));

        AoARelax_=readScalar(alphaDict.lookup
        (
            "relax"
        ));

        AoATol_=etaDict.lookupOrDefault
        (
            "tolerance",
            1e-6
        );

        //Read active time
        activeTime_ = dict.lookupOrDefault
        (
            "activeTime",
            0.0
        );

        //Read smoothing axial flow factor option
        bSmootha_ = dict.lookupOrDefault
        (
            "smoothInflowFactor",
            true
        );

        //Resize necessary lists of BEMT model
        resizeLists();

        //Distribute cells to annuli
        distributeCellsToVirtualAnnuli();

        //Interpolate annuli's parameters
        interpolateAnnuliParams();

        //Sort cell by angle
        sortCellsByAngle();

        //Calculate non-dimensional radius of each annuli
        createNondimRList();

        //Calculate volume of each annuli
        calcAnnuliVolume();

        //Read dynamic scale if available
        readDynamicScaleDict(dict);

        //Read open water correction
        readOpenWaterCorrectionDict(dict);

        //Read write option
        readWriteOption(dict);

        //Read weights of velocity correction polynomial
        readUCellCorrWeight(dict);

        //Generate the list of neighbors of cells in cellZone
        genListProbeCells();

        //Set neccessary parameters for Post processing
        if(postObj_.active())
        {
            postObj_.setCoordSys(coordSys_);
            
            //Initialize post object
            postObj_.initialize();
        }

        //Reset and/or write header
        if (bWriteResult_)
        {
            if (canResetFile())
            {
                resetFile(typeName);
            }
            //resetFile(typeName);
            writeFileHeader(file());
        }
        
        return true;
    }

    return false;
}

void Foam::fv::propellerDiskSource::readDynamicScaleDict(const dictionary& dict)
{
    //Read scales table
    bDynamicScale_ = dict.lookupOrDefault
    (
        "propertiesDynamicScale",
        false
    );

    if (bDynamicScale_)
    {
        List<List<scalar>> scalesTable = dict.lookup("dynamicScales");
        const label nScale = scalesTable.size();

        //Extract scale tables from inputted list
        jSList_.resize(nScale, 0);
        clSList_.resize(nScale, 1);
        cdSList_.resize(nScale, 1);
        cSList_.resize(nScale, 1);
        pSList_.resize(nScale, 1);

        for (label j=0; j<nScale; j++)
        {
            //Order: J, CL, CD, Chord, Pitch
            jSList_[j] = scalesTable[j][0];
            clSList_[j] = scalesTable[j][1];
            cdSList_[j] = scalesTable[j][2];
            cSList_[j] = scalesTable[j][3];
            pSList_[j] = scalesTable[j][4];
        }

        Info << jSList_ << "\n"
            << clSList_ << "\n"
            << cdSList_ << "\n"
            << cSList_ << "\n"
            << pSList_ << "\n";
    }

    //Set inital scale ratios
    clS_ = 1.0;
    cdS_ = 1.0;
    cS_ = 1.0;
    pS_ = 1.0;
}

void Foam::fv::propellerDiskSource::readOpenWaterCorrectionDict(const dictionary& dict)
{
    //Check correct by experiment data
    bCorrectByExp_ = dict.lookupOrDefault
    (
        "correctByOpenWaterData",
        false
    );

    if (bCorrectByExp_)
    {
        const dictionary& openWaterDict
        (
            dict.subDict("openWaterCorrection")
        );
        
        List<List<scalar>> expData = openWaterDict.lookup("openWaterData");
        const label nExp = expData.size();

        //Extract scale tables from inputted list
        jExpList_.resize(nExp, 0);
        kTExpList_.resize(nExp, 1);
        kQExpList_.resize(nExp, 1);
        etaExpList_.resize(nExp, 1);

        for (label j=0; j<nExp; j++)
        {
            //Order: J, KT, KQ
            jExpList_[j] = expData[j][0];
            kTExpList_[j] = expData[j][1];
            kQExpList_[j] = expData[j][2]/10;
            etaExpList_[j] = expData[j][3];
        }

        //Correct tip axial flow factor
        bCorrectTipA_ = openWaterDict.lookupOrDefault
        (
            "correctTipInflowFactor",
            false
        );
    }
}

void Foam::fv::propellerDiskSource::readUCellCorrWeight(const dictionary& dict)
{
    //Set initial value for UCorrectCoef_
    UCorrCoef_ = 1;

    //Check correct by experiment data
    bUCorr_ = dict.lookupOrDefault
    (
        "correctUAtDisk",
        false
    );

    if (bUCorr_)
    {
        const dictionary& corrUDict
        (
            dict.subDict("correctUAtDiskSettings")
        );

        weightUCorr_ = corrUDict.lookup("UDiskCorrectionWeights");

        probDis_=readScalar(corrUDict.lookup
        (
            "probeDistance"
        ));

        Info<< endl << "    Limitation of disk velocity is activated:" << nl
            << "    - Probe distance                     = " << probDis_ << nl
            << "    - Weights of limitation polynomial   = " << weightUCorr_ << endl;
    }
    else
    {
        weightUCorr_.resize(1,1);
        probDis_ = 0.0;

        Info<< endl << "    Limitation of disk velocity is deactivated" << nl << endl;
    }
}

void Foam::fv::propellerDiskSource::readWriteOption(const dictionary& dict)
{
    bWriteResult_ = dict.lookupOrDefault
    (
        "writeResults",
        false
    );

    if (bWriteResult_)
    {
        // Read nOuterCorrector from fvSolution
		dictionary fvSolutionDict;
		IOobject dictIO(
			"fvSolution",
			mesh_.time().system(),
			mesh_,
			IOobject::MUST_READ);
		fvSolutionDict = IOdictionary(dictIO);

        if (fvSolutionDict.found("PIMPLE"))
        {
            const dictionary &PIMPLEDict(
			fvSolutionDict.subDict("PIMPLE"));

            nMaximumOuterCorrector_ = PIMPLEDict.lookupOrDefault(
                "nOuterCorrectors",
                1);
        }
        else
        {
            nMaximumOuterCorrector_ = 1;
        }

        currentTime_ = 0;
        pimpleCounter_ = 0;

        writeInterval_=readScalar(dict.lookup
        (
            "writeInterval"
        ));
    }
}

void Foam::fv::propellerDiskSource::writeResults()
{
    if (bWriteResult_)
    {
        //Only write the result of the last outerCorrector
        if (pimpleCounter_ >= nMaximumOuterCorrector_-1)
        {
            currentTime_ += mesh_.time().deltaTValue();

            if (currentTime_ >= writeInterval_)
            {
                file()
                    << mesh_.time().timeOutputValue() << token::TAB
                    << radsToRpm(omega_) << token::TAB
                    << JAver_ << token::TAB
                    << wTAver_ << token::TAB
                    << T_ << token::TAB
                    << KT_ << token::TAB
                    << Q_ << token::TAB
                    << KQ_ << token::TAB
                    << P_ << token::TAB
                    << eta_ << token::TAB
                    << coordSys_.origin() << token::TAB
                    << coordSys_.e3()
                    << endl;

                currentTime_ = 0;
            }
            pimpleCounter_ = 0;
        }
        else
        {
            pimpleCounter_++;
        }
    }
}

void Foam::fv::propellerDiskSource::distributeCellsToVirtualAnnuli()
{
    //Create a check list to check whether a cell is distributed
    List<bool> distributedCellMarker;
    distributedCellMarker.resize(cells_.size(), false);

    //Initialize cellInAnnu_ and localCellInAnnu_
    for (int n = 0; n < nCellAxial_; n++)
    {
        std::vector<label> temp;
        cellInAnnu_.push_back(temp);
        localCellInAnnu_.push_back(temp);
    }

    //Resize annuOfCell_
    annuOfCell_.resize(cells_.size(), -1);

    //Declare volScalarField to check cell distribution
    /*
    volScalarField annuliOfCells
    (
        IOobject
        (
            "annuliOfCells",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_
    );
    */

    //Loop over a cell zone
    forAll(cells_, i)
    {
        if (area_[i] > ROOTVSMALL)
        {
            label celli = cells_[i];

            scalar radius = x_[i].x();

            if (distributedCellMarker[i] == false) //confirm that the cell hasn't been distributed
            {
                for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
                {
                    scalar ri = 0.5*hubDiameter_ + nAnnu*dr_;
                    scalar rii = ri + dr_;

                    if (
                        radius >= ri && 
                        radius < rii
                        )
                    {
                        distributedCellMarker[i] = true;
                        cellInAnnu_[nAnnu].push_back(celli);
                        localCellInAnnu_[nAnnu].push_back(i);
                        annuOfCell_[i] = nAnnu;
                        
                        //annuliOfCells[celli] = nAnnu;
                    }
                }
            }
        }
    }

    //Resize nCellsInAnnuli_
    nCellsInAnnuli_.resize(nCellAxial_,0);
    
    //Count number of cells in each annuli
    for (int n = 0; n < nCellAxial_; n++)
    {
        label numCell = cellInAnnu_[n].size();

        nCellsInAnnuli_[n] = numCell;

        nTotalCellsInAnnuli_[n] = returnReduce(numCell,sumOp<scalar>());
    }

    //Write field annuliOfCells to check
    //annuliOfCells.write();
}

void Foam::fv::propellerDiskSource::sortCellsByAngle()
{
    //Sort cell in each annuli and store in cellInAnnu_
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        List<scalar> theta;

        label nCells = nCellsInAnnuli_[nAnnu];
        
        theta.resize(nCells, 0);

        //Store data and sort
        std::vector<std::pair<scalar,label>> thetaCellID;
        std::vector<std::pair<scalar,label>> thetaLocaCellID;
        for (label nC = 0; nC < nCells; nC++)
        {
            label celli = cellInAnnu_[nAnnu][nC];

            //Has to get local ID of cell because x_ is accessed by local ID
            label localCelli = localCellInAnnu_[nAnnu][nC];

            thetaCellID.push_back
            (
                std::make_pair(x_[localCelli].y(),celli)
            );

            thetaLocaCellID.push_back
            (
                std::make_pair(x_[localCelli].y(),localCelli)
            );
        }

        // Sort the vector of pairs
        std::sort(std::begin(thetaCellID), std::end(thetaCellID),
                [](std::pair<scalar,label> const &a, std::pair<scalar,label> const &b)
                {
            return a.first < b.first;
                });

        std::sort(std::begin(thetaLocaCellID), std::end(thetaLocaCellID),
                [](std::pair<scalar,label> const &a, std::pair<scalar,label> const &b)
                {
            return a.first < b.first;
                });

        for(label nC = 0; nC < nCells; nC++)
        {
            theta[nC] = thetaCellID[nC].first;
            cellInAnnu_[nAnnu][nC] = thetaCellID[nC].second;
            localCellInAnnu_[nAnnu][nC] = thetaLocaCellID[nC].second;

            //Output to terminal to check
            /*
            if (Pstream::myProcNo()==4)
            {
                Pout << "Annuli " << nAnnu << ": theta = " << theta[nC] 
                << " : cellID = " << cellInAnnu_[nAnnu][nC]
                << " : local cellID = " << localCellInAnnu_[nAnnu][nC]
                << endl;
            }*/ 
        } 
    }
}

void Foam::fv::propellerDiskSource::resizeLists()
{
    nTotalCellsInAnnuli_.resize(nCellAxial_, -1);

    //Resize wake fraction list
    wT_.resize(nCellAxial_, -1);

    //Resize axial flow factor list
    a_.resize(nCellAxial_, 0.001);

    //Resize circumferenctial flow factor list
    b_.resize(nCellAxial_, 0.001);

    //Resize angle of attack list
    alpha_.resize(nCellAxial_, 0);

    //List of all annuli
    cDList_.resize(nCellAxial_, 0);

    //List of all annuli
    cLList_.resize(nCellAxial_, 0);

    //List of thrust coefficient of all annuli
    kTList_.resize(nCellAxial_, 0);

    //List of torque coefficient of all annuli
    kQList_.resize(nCellAxial_, 0);

    //List of efficiency coefficient of all annuli
    etaList_.resize(nCellAxial_, 0);

    //List of nondimendinal radius of all annuli
    xList_.resize(nCellAxial_, 0);

    //List of volume of all annuli
    VAnnuList_.resize(nCellAxial_, 0);

    //List of axial force density of all annuli
    fAxialDens_.resize(nCellAxial_, 0);

    //List of tangential force density of all annuli
    fTangDens_.resize(nCellAxial_, 0);

    //List of local J
    JList_.resize(nCellAxial_, 0);
}

void Foam::fv::propellerDiskSource::calcWT
(
    const vectorField& U
)
{
    Info<< type() << " output inflow factor list:" << nl;
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        const label nCells = nCellsInAnnuli_[nAnnu];

        scalar dWT(0);

        /* Axial flow factor, is used to calculate
        * axial infinitive velocity from cell's axial velocity:
        *            U_inf = U_cell/(1 + a)
        */
        const scalar a(a_[nAnnu]);
        Info << "    annuli " << nAnnu << ", a = "  << a << "\n";

        for (label nC = 0; nC < nCells-1; nC++)
        {
            // Local cell id
            const label lCell1(localCellInAnnu_[nAnnu][nC]);
            const label lCell2(localCellInAnnu_[nAnnu][nC+1]);

            // Global cell id
            const label cell1(cellInAnnu_[nAnnu][nC]);
            const label cell2(cellInAnnu_[nAnnu][nC+1]);


            const scalar theta1(x_[lCell1].y());
            const scalar theta2(x_[lCell2].y());

            const scalar dTheta(theta2-theta1);

            const scalar Uc1Limit = limitUCell(lCell1, cell1, U);
            const scalar Uc2Limit = limitUCell(lCell2, cell2, U);

            // Calculate wake fraction at each cell
            scalar wT1(0), wT2(0);

            wT1 = (1 - mag(Uc1Limit/(URef_*(1 + a))));//rMean;
            wT2 = (1 - mag(Uc2Limit/(URef_*(1 + a))));//rMean;
            
            if (area_[lCell1] < ROOTVSMALL || dTheta > 0.5)
            {
                wT1 = 0.0;
            }

            if (area_[lCell2] < ROOTVSMALL || dTheta > 0.5)
            {
                wT2 = 0.0;
            }
            

            //Accumulate wake fraction
            dWT += ((wT1+wT2)*dTheta/2)/(mathematical::twoPi);//rMean);
        }

        //Gather results from all processors
        wT_[nAnnu] = returnReduce(dWT,sumOp<scalar>());
    }

    //Correct wake factor at tip
    correctTipWT();
}

void Foam::fv::propellerDiskSource::interpolateAnnuliParams()
{
    //Resize pitch list
    pitch_.resize(nCellAxial_, -1);

    //Resize chord list
    chord_.resize(nCellAxial_, -1);

    //Resize airfoil1 list
    airfoil1_.resize(nCellAxial_, 0);

    //Resize airfoil2 list
    airfoil2_.resize(nCellAxial_, 0);

    //Resize interpolation coefficient list
    invDr_.resize(nCellAxial_, 0);

    // Loop over annuli
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        const scalar r = 0.5*hubDiameter_ + (nAnnu+0.5)*dr_;

        // Intepolate pitch, chord, airfoils, and invDr
        blade_.interpolate
        (
            r,
            pitch_[nAnnu], 
            chord_[nAnnu], 
            airfoil1_[nAnnu], 
            airfoil2_[nAnnu], 
            invDr_[nAnnu]
        );
    }
}

void Foam::fv::propellerDiskSource::alphaLoop
(
    label nAnnu,
    scalar initAlpha,
    scalar x,
    scalar tanPsi,
    scalar theta
)
{
    label iter(0);

    scalar alpha=initAlpha;
    scalar e=1;

    while (e>AoATol_ && iter<=maxAoALoopIter_)
    {
        scalar phi=theta-alpha;
        scalar etai=tanPsi/tan(phi); //OK
        scalar alphaNew(0.0);

        //Run eta loop
        etaLoop(nAnnu, etai, x, tanPsi, phi);
        alphaNew = relax(alpha_[nAnnu], alpha, AoARelax_); //relax new alpha

        if(std::isnan(alphaNew))
        {
            break;
        }

        //Update alpha list
        alpha_[nAnnu] = alphaNew;
        e=mag((alphaNew-alpha)/alphaNew);
        alpha=alphaNew;
        iter++;
    }

    //Store alpha
    alpha_[nAnnu] = alpha;
}

void Foam::fv::propellerDiskSource::etaLoop
(
    label nAnnu,
    scalar etai,
    scalar x,
    scalar tanPsi,
    scalar phi
)
{
    label iter(0);

    const scalar c = chord_[nAnnu]*cS_; //Scaled
    scalar e = 1;

    //Initial eta
    //Note: etai is ideal efficiency
    scalar eta = etai;
    scalar a(0), b(0);
    scalar alpha(0), k(1.0);
    scalar CD(0), CL(0), dKT(0), dKQ(0);
    scalar gamma(0), etaNew(0);

    //Correct axial flow factor in the region of x > 0.95
    while (e>etaTol_ && iter<=maxEtaLoopIter_)
    {
        a=(1-etai)/(etai+pow(tanPsi,2)/eta);
        //Correct a
        limita(nAnnu, a);

        b=1-etai*(1+a);

        //Goldstein factor
        k=GoldsteinFactor(x,phi);

        //Drela tip factor:
        scalar lambdaVal = x*tan(phi);
        scalar tipFactor_f = (nBlades_/2)*(1-x)*(1/lambdaVal);
        scalar tipFactor = 2/mathematical::pi*acos(exp(-tipFactor_f));

        //Calculate dT and CL
        dKT = mathematical::pi*J_*J_*x*k*a*(1+a)*tipFactor;
        dKQ = J_*dKT/(mathematical::twoPi*eta);

        CL = dKT*0.5*propDiameter_*2*4/
        (
            pow(mathematical::pi,2)*
            nBlades_*c*x*x*(1-b)*(1-b)*
            (1/cos(phi))*(1-tan(phi)*tan(gamma))
        );

        //Interpolate alpha and CD from CL
        interpolateByCL(nAnnu, CL, alpha, CD);
        
        //Convert alpha to rad
        //alpha = degToRad(alpha);

        gamma = atan(CD/CL);

        etaNew=tanPsi/tan(phi+gamma); //OK

        if(std::isnan(etaNew))
        {
            break;
        }

        //Relax eta
        etaNew = relax(etaNew,eta,etaRelax_);
        e = mag((etaNew-eta)/etaNew);
        eta = etaNew;
        iter++;
    }

    //Save results
    a_[nAnnu] = a;
    b_[nAnnu] = b;
    alpha_[nAnnu] = alpha;
    cLList_[nAnnu] = CL;
    cDList_[nAnnu] = CD;
    kTList_[nAnnu] = dKT;
    kQList_[nAnnu] = dKQ;
    etaList_[nAnnu] = eta;
}

Foam::scalar Foam::fv::propellerDiskSource::GoldsteinFactor
(
    scalar x,
    scalar phi
)
const
{
    scalar k(1);
    scalar F=nBlades_/(2*x*tan(phi))-0.5;
    
    if (F<=85)
    {
        k=(2/mathematical::pi)*acos(cosh(x*F)/cosh(F));
    }

    return k;
}

void Foam::fv::propellerDiskSource::setJ(scalar J)
{
    J_ = J;
}

void Foam::fv::propellerDiskSource::interpolateByCL
(
    label nAnnu,
    scalar Cl,
    scalar& alpha,  //return value
    scalar& Cd      //return value
)
const
{
    const label i1(airfoil1_[nAnnu]);
    const label i2(airfoil2_[nAnnu]);

    const label profile1 = blade_.profileID()[i1];
    const label profile2 = blade_.profileID()[i2];

    scalar Cd1 = 0.0;
    scalar alpha1 = 0.0;
    profiles_[profile1].alphaCdWithScale(Cl, clS_, cdS_, alpha1, Cd1);

    scalar Cd2 = 0.0;
    scalar alpha2 = 0.0;
    profiles_[profile2].alphaCdWithScale(Cl, clS_, cdS_, alpha2, Cd2);

    scalar invDr(invDr_[nAnnu]);

    alpha = invDr*(alpha2 - alpha1) + alpha1;
    Cd = invDr*(Cd2 - Cd1) + Cd1;
}

Foam::scalar Foam::fv::propellerDiskSource::relax(scalar xNew, scalar xOld, scalar relax)
{
    return (xOld + relax*(xNew-xOld));
}

Foam::scalar Foam::fv::propellerDiskSource::trapezoidal(const List<scalar> &x, const List<scalar> &y)
{
    scalar inte(0);
    const label length(x.size());
    for (int i=1; i<length; i++)
    {
        scalar h(x[i]-x[i-1]);
        scalar s(y[i]+y[i-1]);
        inte += 0.5*h*s;
    }
    return inte;
}

void Foam::fv::propellerDiskSource::solvePropeller()
{
    // This function runs only in master processor
    if (Pstream::master())
    {
        // Loop over annuli
        for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
        {
            // Get wake factor and correct it
            scalar wT = wT_[nAnnu];
            if (wT < 0)
                wT = 0;

            // Advance speed relative with water
            const scalar Ua = URef_*(1 - wT); 
            
            // Advance ratio (rotational speed is in rps)
            const scalar J = Ua/(radsToRpm(omega_)*propDiameter_/60);

            // Store J
            JList_[nAnnu] = J;

            // Save current J to use in the next functions
            setJ(J);

            // Apply scale ratio if necessary
            applyScalesRatios();

            // Normalize radius
            const scalar x(xList_[nAnnu]);//(r/(0.5*propDiameter_));
            
            // Pitch angle (scaled)
            scalar theta(pitch_[nAnnu]*pS_);

            const scalar tanPsi = J/(mathematical::pi*x);

            // Initial value of alpha
            const scalar initAlpha(0.0);

            // Run alpha loop
            alphaLoop(nAnnu, initAlpha, x, tanPsi, theta);
        }

        // Calculate total kT, kQ, eta on disk
        KT_ = trapezoidal(xList_, kTList_);
        KQ_ = trapezoidal(xList_, kQList_);
        eta_ = trapezoidal(xList_, etaList_);

        calcAverageJ();

        // Correct result by experiment data if necessary
        correctByExpData();
    }

    // Synch total KT, KQ, eta, JAver on disk
    Pstream::scatter(KT_);
    Pstream::scatter(KQ_);
    Pstream::scatter(eta_);
    Pstream::scatter(JAver_);

    // Synch lists of propeller characteristics to all processors
    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        scalar KT(kTList_[nAnnu]),
                KQ(kQList_[nAnnu]),
                eta(etaList_[nAnnu]),
                alpha(alpha_[nAnnu]),
                a(a_[nAnnu]),
                b(b_[nAnnu]);
        
        Pstream::scatter(KT);
        Pstream::scatter(KQ);
        Pstream::scatter(eta);
        Pstream::scatter(alpha);
        Pstream::scatter(a);
        Pstream::scatter(b);

        kTList_[nAnnu] = KT;
        kQList_[nAnnu] = KQ;
        etaList_[nAnnu] = eta;
        alpha_[nAnnu] = alpha;
        a_[nAnnu] = a;
        b_[nAnnu] = b;
    }

    //Smooth a and limit a at tip and root if requested
    smoothInflowFactor();
    correctTipInflowFactor();
}

void Foam::fv::propellerDiskSource::apply6DOFCoupling()
{
    // Update propeller attitude accoording to dynamic motion of the coupled object
    if (coupler_.active())
    {
        vector origin = coordSys_.origin();
        vector rAxis = coordSys_.e1();
        vector zAxis = coordSys_.e3();

        // Update
        vector O(0.0,0.0,0.0);

        // For points
        coupler_.updateByTimeStep
        (
            origin,
            true,   // translate it according to dynamic body CoR
            true,   // rotate it around to dynamic body CoR
            false,  // use default CoR center to rotate
            O // place holder
        );

        // For vector
        coupler_.updateByTimeStep
        (
            rAxis,      
            false,  // don't translate it
            true,   // rotate it
            true,   // around input center
            O // which is (0 0 0)
        );

        coupler_.updateByTimeStep
        (
            zAxis,      
            false,  // don't translate it
            true,   // rotate it
            true,   // around input center
            O // which is (0 0 0)
        );
        coupler_.storeCurrentMotionState();
        coordSys_ = coordSystem::cylindrical(origin, zAxis, rAxis);

        Info << nl
            << "6-DoF coupler outputs:" << nl
            << "    New origin                = " << coordSys_.origin() << nl
            << "    New r-axis                = " << coordSys_.e1() << nl
            << "    New psi-axis              = " << coordSys_.e2() << nl
            << "    New z-axis                = " << coordSys_.e3() << endl;
    }
}


void Foam::fv::propellerDiskSource::applyPropellerControl(scalar thrustEff)
{
    if (propellerCtrl_.active())
	{
		scalar dt = mesh_.time().deltaTValue();

        //Project thrust force on resistanceDir direction
        //Note, thrust force acts on z-axis of propeller axis coordSys.e3()
        vector resistanceDir = propellerCtrl_.getResistanceDir();
        const scalar netT = thrustEff*(coordSys_.e3().x()*resistanceDir.x() + coordSys_.e3().y()*resistanceDir.y() + coordSys_.e3().z()*resistanceDir.z());

		scalar newOmega = propellerCtrl_.propellerControlLoop(mag(netT),dt,mesh_,omega_);
		
        // Update omega
        omega_ = newOmega;
	}
}

void Foam::fv::propellerDiskSource::applyCalibrator()
{
    if (calibrator_.active())
	{
        omega_ = calibrator_.doCalib(mesh_,weightUCorr_,wTAver_);
        Info << "    Current propeller speed = " << omega_*9.549297 << " [rpm]" << endl;
    }
}

void Foam::fv::propellerDiskSource::applyScalesRatios()
{
    if (bDynamicScale_)
    {
        label i1 = -1;
        label i2 = -1;
        scalar inv = -1.0;
        interpolateWeights(J_, jSList_, i1, i2, inv);

        //Interpolate scale ratios
        clS_ = inv*(clSList_[i2] - clSList_[i1]) + clSList_[i1];
        cdS_ = inv*(cdSList_[i2] - cdSList_[i1]) + cdSList_[i1];
        cS_ = inv*(cSList_[i2] - cSList_[i1]) + cSList_[i1];
        pS_ = inv*(pSList_[i2] - pSList_[i1]) + pSList_[i1];
    }
    else
    {
        clS_ = 1.0;
        cdS_ = 1.0;
        cS_ = 1.0;
        pS_ = 1.0;
    }
}

void Foam::fv::propellerDiskSource::lookupExpData(scalar J)
{
    if (bCorrectByExp_)
    {
        label i1 = -1;
        label i2 = -1;
        scalar inv = -1.0;
        interpolateWeights(J, jExpList_, i1, i2, inv);

        //Interpolate scale ratios
        KTExp_ = inv*(kTExpList_[i2] - kTExpList_[i1]) + kTExpList_[i1];
        KQExp_ = inv*(kQExpList_[i2] - kQExpList_[i1]) + kQExpList_[i1];
        etaExp_ = inv*(etaExpList_[i2] - etaExpList_[i1]) + etaExpList_[i1];
    }
}

void Foam::fv::propellerDiskSource::correctByExpData()
{
    //Correct calculated KT, KQ and Eta by experiment data
    //- Lookup experiment data from inputted table
    if (bCorrectByExp_)
    {
        lookupExpData(JAver_);

        const scalar KTCoef(KTExp_/KT_);
        const scalar KQCoef(KQExp_/KQ_);
        const scalar etaCoef(etaExp_/eta_);

        KT_ = KTCoef*KT_;
        KQ_ = KQCoef*KQ_;
        eta_ = etaCoef*eta_;

        for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
        {
            kTList_[nAnnu] = kTList_[nAnnu]*KTCoef;
            kQList_[nAnnu] = kQList_[nAnnu]*KQCoef;
            etaList_[nAnnu] = etaList_[nAnnu]*etaCoef;
        }

        //Correct inflow factors (a, b) according to new dKT and dKQ
        /*Following BEMT theory:
            (dKT/dx) = piJ^2xKa(1+a)
            (dKQ/dx) = 0.5pi^2Jx^3Kb(1+a)
            b = 1-eta/(1+a)
        Take a ratio of new and old dKT/dx
            (dKT/dx)_new/(dKT/dx)_old = aNew(1+aNew)/aOld(1+Old) = KTCoef
        Then solve for aNew
        Solve bNew from (dKQ/dx) equation
        */

        for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
        {
            const scalar CKT = -a_[nAnnu]*(1+a_[nAnnu])*KTCoef;

            if (1-4*CKT >= 0) //Can't calculate DKT if 1-4*CKT < 0
            {
                scalar DKT = pow(1-4*CKT,0.5);
                scalar aNew = (-1+DKT)/2;
                //Correct a
                limita(nAnnu, aNew);

                scalar bNew = KQCoef*b_[nAnnu]*(1+a_[nAnnu])/(1+aNew);

                a_[nAnnu] = aNew;
                b_[nAnnu] = bNew;
            }            
        }

        // Smooth a and limit a at tip and root if requested
        smoothInflowFactor();
        correctTipInflowFactor();
    }
}

void Foam::fv::propellerDiskSource::interpolateWeights
(
    const scalar& xIn,
    const List<scalar>& values,
    label& i1,
    label& i2,
    scalar& ddx
) const
{
    i2 = 0;
    const label nElem = values.size();

    if (nElem == 1)
    {
        i1 = i2;
        ddx = 0.0;
        return;
    }
    else
    {
        while ((i2 < nElem) && (values[i2] < xIn))
        {
            i2++;
        }

        if (i2 == 0)
        {
            i1 = i2;
            ddx = 0.0;
            return;
        }
        else if (i2 == nElem)
        {
            i2 = nElem - 1;
            i1 = i2;
            ddx = 0.0;
            return;
        }
        else
        {
            i1 = i2 - 1;
            ddx = (xIn - values[i1])/(values[i2] - values[i1]);
        }
    }
}

Foam::scalar Foam::fv::propellerDiskSource::lookupAtX
(
    const scalar& xIn,
    const List<scalar>& values,
    const List<scalar>& yValues
)
{
    label i1 = -1;
    label i2 = -1;
    scalar inv = -1.0;
    interpolateWeights(xIn, values, i1, i2, inv);

    return (inv*(yValues[i2] - yValues[i1]) + yValues[i1]);
}

void Foam::fv::propellerDiskSource::correctTipInflowFactor()
{
    /*
    const scalar aSample = lookupAtX(0.5,xList_,a_);

    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        //Correct tip inflow factor
        if (bCorrectTipA_ && xList_[nAnnu]>correctTipRange_)
        {
            // Set a = a at r/R = 0.5
            a_[nAnnu] = aSample;
        }
    }
    */

	if ((bCorrectTipA_))
	{
        //Assume that the last section doesn't produce thrust/torque due to its small chord length
		a_[nCellAxial_ -1] = 0.01;

        //Correct inflow factor at root
        a_[0] = 0.01;
	}
}

void Foam::fv::propellerDiskSource::correctTipWT()
{
    const scalar wLim = lookupAtX(correctTipRange_,xList_,wT_);

    for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
    {
        //Correct tip inflow factor
        if (bCorrectTipA_ && xList_[nAnnu]>correctTipRange_)
        {
            // Set wT = wT at r/R = correctTipRange_
            wT_[nAnnu] = wLim;
        }
    }
}

Foam::scalar Foam::fv::propellerDiskSource::averageList
(
    const List<scalar> &input
)
{
    const label l = input.size();
    scalar sum = 0;
    for (label i = 0; i < l; i++)
    {
        sum += input[i];
    }
    return (sum/l);
}

void Foam::fv::propellerDiskSource::calcAverageJ()
{
    //JAver_ = trapezoidal(xList_, JList_)/(xList_[nCellAxial_-1]-xList_[0]);

    scalar wTAver = trapezoidal(xList_, wT_)/(1-hubRatio_); //(xList_[nCellAxial_-1]-xList_[0]);

    //Correct wTAver
    if (wTAver < 0)
        wTAver = 0;

    const scalar Ua = URef_*(1 - wTAver); 
    
    // Advance ratio (rotational speed is in rps)
    JAver_ = Ua/(radsToRpm(omega_)*propDiameter_/60);

}

void Foam::fv::propellerDiskSource::genListProbeCells()
{
    /* Summary: This function finds cells whose distance to cell P is equal to probDis_ on both sides of disk
    Below is the brief of what this function do:
    1. The issue of function findCell()
        findCell() is used to find a cell containing inputted point. When running in parallel, this function must be called
        by ALL processors because it has function mpi::Waitall() in its definition, which requires all processors to reach here
        otherwise the solver will be stucked.
    2. Idea of this function
        To overcome the issue of findCell() when running in parallel, i followed the below steps:
        - In each processor, find the fore and aft points of all cells in the cellzone. Some processors may contain a part of
        cellzone, some may not, no problem.
        - Gather the list of fore and aft points from all processor to the master processor (returned by this: Pstream::master()).
        Function Pstream::gatherList() does this.
        - Scatter the lists to all processor by using Pstream::scatterList().
        - In each processor, call findCell() to find fore and aft cells using points in the fore and aft lists. Because the
        lists are now the same for all processors, findCell() will run without crashing.
        - In each processor, when one cell is found, store its global id and the processor id where it was found in these lists:
        probeCellFList, probeCellAList, procFoundFList, procFoundAList.
        - Again, gather and then scatter probeCellFList, probeCellAList, procFoundFList, procFoundAList to all processors.
    probeCellFList, probeCellAList, procFoundFList, procFoundAList will be used later in function limitUCell().
    */

    if (bUCorr_)
    {
        Info<< "    Find probe cells using probe distance = " << probDis_ << " [m]" << endl << endl;

        List<label> procRank;
        procRank.resize(cells_.size(), -1);

        point temp(0, 0, 0);
        List<point> probeCoordsF;
        List<point> probeCoordsA;
        probeCoordsF.resize(cells_.size(),temp);
        probeCoordsA.resize(cells_.size(),temp);

        // Calculate probe point coordinates of probe cells (A is Aft side, F is Front side of disk)
        forAll(cells_, i)
        {
            procRank[i] = Pstream::myProcNo();

            // Global cell ID
            const label celli = cells_[i];

            // Get cell center of current cell
            const vector CP = mesh_.C()[celli];

            // Determine locations of 2 probing points 
            const point probePtF
            (
                CP.x()+probDis_*coordSys_.e3().x(),
                CP.y()+probDis_*coordSys_.e3().y(),
                CP.z()+probDis_*coordSys_.e3().z()
            );

            const point probePtA
            (
                CP.x()-probDis_*coordSys_.e3().x(),
                CP.y()-probDis_*coordSys_.e3().y(),
                CP.z()-probDis_*coordSys_.e3().z()
            );

            // Store coordinates
            probeCoordsF[i] = probePtF;
            probeCoordsA[i] = probePtA;
        }

        // Gather procRank_
        List<List<label>> gatheredProcRank(Pstream::nProcs());
        gatheredProcRank[Pstream::myProcNo()] = procRank;

        Pstream::gatherList(gatheredProcRank);
        Pstream::scatterList(gatheredProcRank);

        // Append gathered data to final procRankFinal list
        List<label> procRankFinal;
        for(label iProc=0; iProc<Pstream::nProcs(); iProc++)
        {
            for (label i=0; i<gatheredProcRank[iProc].size(); i++)
            {
                procRankFinal.push_back(gatheredProcRank[iProc][i]);
            }
        }

        // Gather probeCoordsF and probeCoordsA
        List<List<point>> gatheredProbeCoordsF(Pstream::nProcs());
        List<List<point>> gatheredProbeCoordsA(Pstream::nProcs());
        gatheredProbeCoordsF[Pstream::myProcNo()] = probeCoordsF;
        gatheredProbeCoordsA[Pstream::myProcNo()] = probeCoordsA;

        Pstream::gatherList(gatheredProbeCoordsF);
        Pstream::scatterList(gatheredProbeCoordsF);
        Pstream::gatherList(gatheredProbeCoordsA);
        Pstream::scatterList(gatheredProbeCoordsA);

        // Append gathered data to probeCoordsAFinal and probeCoordsFFinal list
        List<point> probeCoordsFFinal;
        List<point> probeCoordsAFinal;
        for(label iProc=0; iProc<Pstream::nProcs(); iProc++)
        {
            for (label i=0; i<gatheredProbeCoordsF[iProc].size(); i++)
            {
                probeCoordsFFinal.push_back(gatheredProbeCoordsF[iProc][i]);
            }

            for (label j=0; j<gatheredProbeCoordsA[iProc].size(); j++)
            {
                probeCoordsAFinal.push_back(gatheredProbeCoordsA[iProc][j]);
            }
        }

        // Find probe cells
        // Lists of probe cells
        List<label> probeCellFList;
        probeCellFList.resize(procRankFinal.size(),-2);
        List<label> probeCellAList;
        probeCellAList.resize(procRankFinal.size(),-2);
        
        //Lists of processors where probe cell is found
        List<label> procFoundFList;
        procFoundFList.resize(procRankFinal.size(),-2);
        List<label> procFoundAList;
        procFoundAList.resize(procRankFinal.size(),-2);

        for (label iPt=0; iPt < procRankFinal.size(); iPt++)
        {
            // Find cell
            label probeCellF = mesh_.findCell(probeCoordsFFinal[iPt]);
            label probeCellA = mesh_.findCell(probeCoordsAFinal[iPt]);

            // Mark processor where cells are found
            label foundF(-1);
            label foundA(-1);

            if (probeCellF != -1)
                foundF = Pstream::myProcNo();
            
            if (probeCellA != -1)
                foundA = Pstream::myProcNo();

            reduce(probeCellF, maxOp<label>());
            reduce(probeCellA, maxOp<label>());
            reduce(foundF, maxOp<label>());
            reduce(foundA, maxOp<label>());

            // Store data
            probeCellFList[iPt] = probeCellF;
            probeCellAList[iPt] = probeCellA;
            procFoundFList[iPt] = foundF;
            procFoundAList[iPt] = foundA;

            // Each processor gets its own final data
            if (Pstream::myProcNo() == procRankFinal[iPt])
            {
                probeCellsF_.push_back(probeCellFList[iPt]);
                probeCellsA_.push_back(probeCellAList[iPt]);
                procRankFoundF_.push_back(procFoundFList[iPt]);
                procRankFoundA_.push_back(procFoundAList[iPt]);
            }
        }

        /*
        volScalarField probingCells
        (
            IOobject
            (
                "probingCells",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_
        );

        forAll(cells_, i)
        {
            if (procRankFoundF_[i] == procRankFoundA_[i])
            {
                probingCells[probeCellsF_[i]] = 1;
                probingCells[probeCellsA_[i]] = 2;
            }
        }
        probingCells.write();
        */
    }
}

Foam::scalar Foam::fv::propellerDiskSource::limitUCell
(
    const label lCellId,    //local cell id
    const label cellId,     //global cell id
    const vectorField& U    //field U
)
{
    // Cached position-dependent rotations available?
    const bool hasCache = bool(Rcyl_);

    // Calculate Ucell of input cell
    const tensor RcylP =
    (
        hasCache
        ? (*Rcyl_)[lCellId]
        : coordSys_.R(mesh_.C()[cellId])
    );

    // Transform velocity into local cylindrical reference frame
    vector UcP = invTransform(RcylP, U[cellId]);

    // Transform velocity into local coning system
    UcP = transform(Rcone_[lCellId], UcP); 


    // Calculate average of 2 cells in front and after cell P
    scalar UcLim(0);
    if (bUCorr_ && (probeCellsF_.size() > 0) && procRankFoundF_[lCellId] == procRankFoundA_[lCellId])
    {
        const label cellF = probeCellsF_[lCellId];
        const label cellA = probeCellsA_[lCellId];

        const vector UF = U[cellF];
        const vector UA = U[cellA];
        const scalar axialUF = mag(UF.x()*coordSys_.e3().x() + UF.y()*coordSys_.e3().y() + UF.z()*coordSys_.e3().z());
        const scalar axialUA = mag(UA.x()*coordSys_.e3().x() + UA.y()*coordSys_.e3().y() + UA.z()*coordSys_.e3().z());

        // Calculate inverse distance weights
        const scalar wCellF = 1/(
            pow(mesh_.C()[cellId].x()-mesh_.C()[cellF].x(),2) +
            pow(mesh_.C()[cellId].y()-mesh_.C()[cellF].y(),2) +
            pow(mesh_.C()[cellId].z()-mesh_.C()[cellF].z(),2)
        );

        const scalar wCellA = 1/(
            pow(mesh_.C()[cellId].x()-mesh_.C()[cellA].x(),2) +
            pow(mesh_.C()[cellId].y()-mesh_.C()[cellA].y(),2) +
            pow(mesh_.C()[cellId].z()-mesh_.C()[cellA].z(),2)
        );
        
        UcLim = (axialUF*wCellF + axialUA*wCellA)/(wCellF + wCellA);
        //UcLim = 0.5*(axialUF + axialUA);
    }
    else
    {
        UcLim = mag(UcP.z());
    }

    return UcLim*UCorrCoef_;
}

void Foam::fv::propellerDiskSource::calcUCorrectCoef()
{
    if (bUCorr_)
    {
        UCorrCoef_ = 0;
        const scalar maxPow(weightUCorr_.size()-1);
        for (label i=0; i<weightUCorr_.size(); i++)
        {
            UCorrCoef_ += weightUCorr_[i]*pow(JAver_,maxPow-i);
        }
    }
    else
    {
        UCorrCoef_ = 1;
    }
    
}

void Foam::fv::propellerDiskSource::smoothList(List<scalar> &inputList, Foam::label windowSize)
{
    const label n(inputList.size());

    List<scalar> smoothedList;
    smoothedList.resize(n, 0);

    //Smooth inputList and store to smoothedList
    for (label i = 0; i < n; ++i)
    {
        scalar sum = 0.0;
        label count = 0;

        for (int j = i-windowSize; j < i+windowSize; ++j)
        {
            if (j>=0 && j<n)
            {
                sum+=inputList[j];
                count++;
            }
        }
        smoothedList[i]=sum/count; 
    }

    //Write smoothedList to inputList
    for (label i = 0; i < n; ++i)
    {
        inputList[i] = smoothedList[i];
    }
}

void Foam::fv::propellerDiskSource::smoothInflowFactor()
{
    //Smooth a
    if (bSmootha_)
    {
        Info<< type() << " output: smoothing inflow factor list\n";
        smoothList(a_,4);
    }
}

void Foam::fv::propellerDiskSource::limita(Foam::label nAnnu, Foam::scalar &a)
{
    /* Limit a factor to avoid unphysical a
    */
    if (a >= aMax_)
    {
        a = aMax_;
    }
    else if (a <= 0)
    {
		//1st correction
		if (nAnnu == 0)
		{
			a = a_[1];
		}
		else if (nAnnu == nCellAxial_ - 1)
		{
			a = a_[nCellAxial_ - 2];
		}
		else
		{
			a = 0.5*(a_[nAnnu+1]+a_[nAnnu-1]);
		}
    }

    //Correct again if 1st correction failed
    if (a <= 0)
    {
        a = 0.01;
    }
	
	//Correct tip inflow factor
	if (xList_[nAnnu]>correctTipRange_)
	{
		a = lookupAtX(correctTipRange_,xList_,a_);
	}
}

void Foam::fv::propellerDiskSource::resetModel()
{
	/*This function sets values of some lists to it's initial values
	at one or many specific times (listed in the list resetTimesList_)
	The purpose of this function is to "simulate" the action of stopping
	solver and rerunning
	*/
	
	//Check reset condition
	bool bReset(false);
	for (label i = 0; i < resetTimesList_.size(); ++i)
    {
		if (
		(resetTimesCheck_[i] == false) && //condition is true when time i hasn't been reset
		(resetTimesList_[i] > mesh_.time().value()) &&
		(resetTimesList_[i] <= mesh_.time().value() + mesh_.time().deltaTValue())
		)
		{
			bReset = true;
			resetTimesCheck_[i] = true;
		}
	}
	
	//Reset
	if (bReset)
	{
		read(coeffs_);
		//for (label nAnnu = 0; nAnnu < nCellAxial_; nAnnu++)
		//{
			//Wake fraction list
			//wT_[nAnnu] = -1;

			//Axial flow factor list
			//a_[nAnnu] = 0.001;

			//Circumferenctial flow factor list
			//b_[nAnnu] = 0.001;

			//Angle of attack list
			//alpha_[nAnnu] = 0;

			//List of local J
			//JList_[nAnnu] = 0.001;
			
			
		//}
	}
}

coordSystem::cylindrical Foam::fv::propellerDiskSource::coordinateSys() const
{
    return coordSys_;
}

Foam::scalar Foam::fv::propellerDiskSource::diameter() const
{
    return propDiameter_;
}

Foam::scalar Foam::fv::propellerDiskSource::getRPM() const
{
	return radsToRpm(omega_);
}

Foam::scalar Foam::fv::propellerDiskSource::getRelativeJ() const
{
	return JAver_;
}

Foam::scalar Foam::fv::propellerDiskSource::getWT() const
{
	return wTAver_;
}

Foam::scalar Foam::fv::propellerDiskSource::getThurst() const
{
	return T_;
}

Foam::scalar Foam::fv::propellerDiskSource::getThurstCoeff() const
{
	return KT_;
}

Foam::scalar Foam::fv::propellerDiskSource::getTorque() const
{
	return Q_;
}

Foam::scalar Foam::fv::propellerDiskSource::getTorqueCoeff() const
{
	return KQ_;
}

Foam::scalar Foam::fv::propellerDiskSource::getPower() const
{
	return P_;
}

Foam::scalar Foam::fv::propellerDiskSource::getEfficiency() const
{
	return eta_;
}
// ************************************************************************* //