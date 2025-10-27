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

\*---------------------------------------------------------------------------*/

#include "sectionForces.H"
#include "fvcGrad.H"
#include "porosityModel.H"
#include "turbulentTransportModel.H"
#include "turbulentFluidThermoModel.H"
#include "cartesianCS.H"
#include "addToRunTimeSelectionTable.H"
#include <string>
#include "plane.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(sectionForces, 0);
    addToRunTimeSelectionTable(functionObject, sectionForces, dictionary);
}
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::functionObjects::sectionForces::setCoordinateSystem
(
    const dictionary& dict,
    const word& e3Name,
    const word& e1Name
)
{
    point origin(Zero);

    // With objectRegistry for access to indirect (global) coordinate systems
    coordSysPtr_ = coordinateSystem::NewIfPresent(obr_, dict);

    if (coordSysPtr_)
    {
        // Report ...
    }
    else if (dict.readIfPresent("CofR", origin))
    {
        const vector e3
        (
            e3Name.empty() ? vector(0, 0, 1) : dict.get<vector>(e3Name)
        );
        const vector e1
        (
            e1Name.empty() ? vector(1, 0, 0) : dict.get<vector>(e1Name)
        );

        coordSysPtr_.reset(new coordSystem::cartesian(origin, e3, e1));
    }
    else
    {
        // No 'coordinateSystem' or 'CofR'
        // - enforce a cartesian system

        coordSysPtr_.reset(new coordSystem::cartesian(dict));
    }

    const auto& coordSys = coordSysPtr_();
    bkCofR_ = coordSys.origin();
}


Foam::volVectorField& Foam::functionObjects::sectionForces::force()
{
    auto* forcePtr = mesh_.getObjectPtr<volVectorField>(scopedName("force"));

    if (!forcePtr)
    {
        forcePtr = new volVectorField
        (
            IOobject
            (
                scopedName("force"),
                time_.timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::REGISTER
            ),
            mesh_,
            dimensionedVector(dimForce, Zero)
        );

        mesh_.objectRegistry::store(forcePtr);
    }

    return *forcePtr;
}


Foam::volVectorField& Foam::functionObjects::sectionForces::moment()
{
    auto* momentPtr = mesh_.getObjectPtr<volVectorField>(scopedName("moment"));

    if (!momentPtr)
    {
        momentPtr = new volVectorField
        (
            IOobject
            (
                scopedName("moment"),
                time_.timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::REGISTER
            ),
            mesh_,
            dimensionedVector(dimForce*dimLength, Zero)
        );

        mesh_.objectRegistry::store(momentPtr);
    }

    return *momentPtr;
}


void Foam::functionObjects::sectionForces::initialise()
{
    if (initialised_)
    {
        return;
    }

    if (directForceDensity_)
    {
        if (!foundObject<volVectorField>(fDName_))
        {
            FatalErrorInFunction
                << "Could not find " << fDName_ << " in database"
                << exit(FatalError);
        }
    }
    else
    {
        if
        (
            !foundObject<volVectorField>(UName_)
         || !foundObject<volScalarField>(pName_)
        )
        {
            FatalErrorInFunction
                << "Could not find U: " << UName_
                << " or p:" << pName_ << " in database"
                << exit(FatalError);
        }

        if (rhoName_ != "rhoInf" && !foundObject<volScalarField>(rhoName_))
        {
            FatalErrorInFunction
                << "Could not find rho:" << rhoName_ << " in database"
                << exit(FatalError);
        }
    }

    initialised_ = true;
}


void Foam::functionObjects::sectionForces::reset()
{
    //forceP_ = Zero;
    //forceV_ = Zero;
    //forceI_ = Zero;
    //momentP_ = Zero;
    //momentV_ = Zero;
    //momentI_ = Zero;

    sumPatchForcesP_ = Zero;
    sumPatchForcesV_ = Zero;
    sumPatchMomentsP_ = Zero;
    sumPatchMomentsV_ = Zero;

    sumInternalForces_ = Zero;
    sumInternalMoments_ = Zero;

    auto& force = this->force();
    auto& moment = this->moment();

    if (porosity_)
    {
        force == dimensionedVector(force.dimensions(), Zero);
        moment == dimensionedVector(moment.dimensions(), Zero);
    }
    else
    {
        constexpr bool updateAccessTime = false;
        for (const label patchi : patchIDs_)
        {
            force.boundaryFieldRef(updateAccessTime)[patchi] = Zero;
            moment.boundaryFieldRef(updateAccessTime)[patchi] = Zero;
        }
    }
}


Foam::tmp<Foam::symmTensorField>
Foam::functionObjects::sectionForces::devRhoReff
(
    const tensorField& gradUp,
    const label patchi
) const
{
    typedef incompressible::turbulenceModel icoTurbModel;
    typedef compressible::turbulenceModel cmpTurbModel;

    if (foundObject<icoTurbModel>(icoTurbModel::propertiesName))
    {
        const auto& turb =
            lookupObject<icoTurbModel>(icoTurbModel::propertiesName);

        return -rho(patchi)*turb.nuEff(patchi)*devTwoSymm(gradUp);
    }
    else if (foundObject<cmpTurbModel>(cmpTurbModel::propertiesName))
    {
        const auto& turb =
            lookupObject<cmpTurbModel>(cmpTurbModel::propertiesName);

        return -turb.muEff(patchi)*devTwoSymm(gradUp);
    }
    else if (foundObject<fluidThermo>(fluidThermo::dictName))
    {
        const auto& thermo = lookupObject<fluidThermo>(fluidThermo::dictName);

        return -thermo.mu(patchi)*devTwoSymm(gradUp);
    }
    else if (foundObject<transportModel>("transportProperties"))
    {
        const auto& laminarT =
            lookupObject<transportModel>("transportProperties");

        return -rho(patchi)*laminarT.nu(patchi)*devTwoSymm(gradUp);
    }
    else if (foundObject<dictionary>("transportProperties"))
    {
        const auto& transportProperties =
            lookupObject<dictionary>("transportProperties");

        const dimensionedScalar nu("nu", dimViscosity, transportProperties);

        return -rho(patchi)*nu.value()*devTwoSymm(gradUp);
    }
    else
    {
        FatalErrorInFunction
            << "No valid model for viscous stress calculation"
            << exit(FatalError);

        return volSymmTensorField::null();
    }
}


Foam::tmp<Foam::volScalarField> Foam::functionObjects::sectionForces::mu() const
{
    if (foundObject<fluidThermo>(basicThermo::dictName))
    {
        const auto& thermo = lookupObject<fluidThermo>(basicThermo::dictName);

        return thermo.mu();
    }
    else if (foundObject<transportModel>("transportProperties"))
    {
        const auto& laminarT =
            lookupObject<transportModel>("transportProperties");

        return rho()*laminarT.nu();
    }
    else if (foundObject<dictionary>("transportProperties"))
    {
        const auto& transportProperties =
             lookupObject<dictionary>("transportProperties");

        const dimensionedScalar nu("nu", dimViscosity, transportProperties);

        return rho()*nu;
    }
    else
    {
        FatalErrorInFunction
            << "No valid model for dynamic viscosity calculation"
            << exit(FatalError);

        return volScalarField::null();
    }
}


Foam::tmp<Foam::volScalarField> Foam::functionObjects::sectionForces::rho() const
{
    if (rhoName_ == "rhoInf")
    {
        return tmp<volScalarField>::New
        (
            IOobject
            (
                "rho",
                mesh_.time().timeName(),
                mesh_
            ),
            mesh_,
            dimensionedScalar(dimDensity, rhoRef_)
        );
    }

    return (lookupObject<volScalarField>(rhoName_));
}


Foam::tmp<Foam::scalarField>
Foam::functionObjects::sectionForces::rho(const label patchi) const
{
    if (rhoName_ == "rhoInf")
    {
        return tmp<scalarField>::New
        (
            mesh_.boundary()[patchi].size(),
            rhoRef_
        );
    }

    const auto& rho = lookupObject<volScalarField>(rhoName_);
    return rho.boundaryField()[patchi];
}


Foam::scalar Foam::functionObjects::sectionForces::rho(const volScalarField& p) const
{
    if (p.dimensions() == dimPressure)
    {
        return 1;
    }

    if (rhoName_ != "rhoInf")
    {
        FatalErrorInFunction
            << "Dynamic pressure is expected but kinematic is provided."
            << exit(FatalError);
    }

    return rhoRef_;
}


void Foam::functionObjects::sectionForces::addToPatchFields
(
    const label patchi,
    const vectorField& Md,
    const vectorField& fP,
    const vectorField& fV
)
{
    constexpr bool updateAccessTime = false;

    sumPatchForcesP_ += sum(fP);
    sumPatchForcesV_ += sum(fV);
    force().boundaryFieldRef(updateAccessTime)[patchi] += fP + fV;

    const vectorField mP(Md^fP);
    const vectorField mV(Md^fV);

    sumPatchMomentsP_ += sum(mP);
    sumPatchMomentsV_ += sum(mV);
    moment().boundaryFieldRef(updateAccessTime)[patchi] += mP + mV;
}


void Foam::functionObjects::sectionForces::addToInternalField
(
    const labelList& cellIDs,
    const vectorField& Md,
    const vectorField& f
)
{
    auto& force = this->force();
    auto& moment = this->moment();

    forAll(cellIDs, i)
    {
        const label celli = cellIDs[i];

        sumInternalForces_ += f[i];
        force[celli] += f[i];

        const vector m(Md[i]^f[i]);
        sumInternalMoments_ += m;
        moment[celli] = m;
    }
}


void Foam::functionObjects::sectionForces::createIntegratedDataFiles()
{
    if (!forceFilePtr_)
    {
        forceFilePtr_ = newFileAtStartTime("force");
        writeIntegratedDataFileHeader("Force", forceFilePtr_());
    }

    if (!momentFilePtr_)
    {
        momentFilePtr_ = newFileAtStartTime("moment");
        writeIntegratedDataFileHeader("Moment", momentFilePtr_());
    }

    if (crossSectionActive_)
    {
        for (int iplane = 0; iplane < nPlanes_; iplane++)
        {
            if (!planeMomentsPtrList_[iplane] && bWriteSecData_[iplane])
            {
                word fileName = "MomentsOnPlane_"+planeNames_[iplane];
                planeMomentsPtrList_[iplane] = newFileAtStartTime(fileName);
                writeIntegratedDataOnPlaneFileHeader(fileName, iplane, planeMomentsPtrList_[iplane]());
            }

            if (!planeForcesPtrList_[iplane] && bWriteSecData_[iplane])
            {
                word fileName = "ForcesOnPlane_"+planeNames_[iplane];
                planeForcesPtrList_[iplane] = newFileAtStartTime(fileName);
                writeIntegratedDataOnPlaneFileHeader(fileName, iplane, planeForcesPtrList_[iplane]());
            }
        }

        if (!secForceFilePtr_)
        {
            secForceFilePtr_ = newFileAtStartTime("sectionForces");
            writeIntegratedSectionsDataFileHeader("SectionForces", secForceFilePtr_());
        }

        if (!secMomentFilePtr_)
        {
            secMomentFilePtr_ = newFileAtStartTime("sectionMoments");
            writeIntegratedSectionsDataFileHeader("SectionMoments", secMomentFilePtr_());
        }

        if (!maxBendLogPtr_)
        {
            maxBendLogPtr_ = newFileAtStartTime("maxBendingMomentLog");
            writeBendingMomentLogHeader("Max bending moment log", maxBendLogPtr_());
        }
    }
/*
    if (!binFilePtr_)
    {
        binFilePtr_ = newFileAtStartTime("bins");
        // bin data

        writeCommented(binFilePtr_(), "Time");

        writeHeader(binFilePtr_(), "Force bins");
        writeHeaderValue(binFilePtr_(), "bins", nBin_);
        writeHeaderValue(binFilePtr_(), "start", binMin_);
        writeHeaderValue(binFilePtr_(), "delta", binDx_);
        writeHeaderValue(binFilePtr_(), "direction", binDir_);

        vectorField binPoints(nBin_);
        writeCommented(binFilePtr_(), "x co-ords  :");
        forAll(binPoints, pointi)
        {
            binPoints[pointi] = (binMin_ + (pointi + 1)*binDx_)*binDir_;
            writeTabbed(binFilePtr_(), std::to_string(binPoints[pointi].x()));
            //binFilePtr_ << '\t' << binPoints[pointi].x();
        }
        binFilePtr_() << endl;

        writeCommented(binFilePtr_(), "y co-ords  :");
        forAll(binPoints, pointi)
        {
            //binFilePtr_ << '\t' << binPoints[pointi].y();
            writeTabbed(binFilePtr_(), std::to_string(binPoints[pointi].y()));
        }
        binFilePtr_() << endl;

        writeCommented(binFilePtr_(), "z co-ords  :");
        forAll(binPoints, pointi)
        {
            //binFilePtr_ << '\t' << binPoints[pointi].z();
            writeTabbed(binFilePtr_(), std::to_string(binPoints[pointi].z()));
        }
        binFilePtr_() << endl;

        for (label j = 0; j < nBin_; j++)
        {
            const word jn('(' + Foam::name(j) + ')');
            const word f("forces" + jn + forceTypes);
            const word m("moments" + jn + forceTypes);

            binFilePtr_<< '\t' << f << '\t' << m;
        }
        
    }
    */
}

void Foam::functionObjects::sectionForces::writeIntegratedDataFileHeader
(
    const word& header,
    OFstream& os
) const
{
    const auto& coordSys = coordSysPtr_();
    const auto vecDesc = [](const word& root)->string
    {
        return root + "_x " + root + "_y " + root + "_z";
    };
    writeHeader(os, header);
    writeHeaderValue(os, "CofR", coordSys.origin());
    writeHeader(os, "");
    writeCommented(os, "Time");
    writeTabbed(os, vecDesc("total"));
    writeTabbed(os, vecDesc("pressure"));
    writeTabbed(os, vecDesc("viscous"));

    if (porosity_)
    {
        writeTabbed(os, vecDesc("porous"));
    }

    os  << endl;
}

void Foam::functionObjects::sectionForces::writeIntegratedDataOnPlaneFileHeader
(
    const word& header,
    label planeID,
    OFstream& os
) const
{
    const auto& coordSys = coordSysPtr_();
    writeHeader(os, header);
    writeHeaderValue(os, "CofR", coordSys.origin());
    writeHeader(os, "");
    
    writeCommented(os, "Time");
    writeCommented(os, "XCoord");
    for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
    {
        for (auto i = 0; i < gIntMidPoints_[planeID][patchi].size(); ++i)
        {
            writeValue(os, gIntMidPoints_[planeID][patchi][i].x());
        }
    }
    os  << endl;
    writeCommented(os, "-");
    writeCommented(os, "YCoord");
    for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
    {
        for (auto i = 0; i < gIntMidPoints_[planeID][patchi].size(); ++i)
        {
            writeValue(os, gIntMidPoints_[planeID][patchi][i].y());
        }
    }
    os  << endl;
    writeCommented(os, "-");
    writeCommented(os, "ZCoord");
    for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
    {
        for (auto i = 0; i < gIntMidPoints_[planeID][patchi].size(); ++i)
        {
            writeValue(os, gIntMidPoints_[planeID][patchi][i].z());
        }
    }
    os  << endl;
}

void Foam::functionObjects::sectionForces::writeIntegratedSectionsDataFileHeader
(
    const word& header,
    OFstream& os
) const
{
    const auto& coordSys = coordSysPtr_();
    writeHeader(os, header);
    writeHeaderValue(os, "CofR", coordSys.origin());
    writeHeader(os, "");
    
    writeCommented(os, "Time");
    writeCommented(os, "XCoord");
    for (auto seci = 0; seci < planes_.size(); ++seci)
    {
        writeValue(os, planes_[seci].origin().x());
    }
    os  << endl;
    writeCommented(os, "-");
    writeCommented(os, "YCoord");
    for (auto seci = 0; seci < planes_.size(); ++seci)
    {
        writeValue(os, planes_[seci].origin().y());
    }
    os  << endl;
    writeCommented(os, "-");
    writeCommented(os, "ZCoord");
    for (auto seci = 0; seci < planes_.size(); ++seci)
    {
        writeValue(os, planes_[seci].origin().z());
    }
    os  << endl;
}

void Foam::functionObjects::sectionForces::writeIntegratedDataFiles()
{
    const auto& coordSys = coordSysPtr_();

    writeIntegratedDataFile
    (
        coordSys.localVector(sumPatchForcesP_),
        coordSys.localVector(sumPatchForcesV_),
        coordSys.localVector(sumInternalForces_),
        forceFilePtr_()
    );

    writeIntegratedDataFile
    (
        coordSys.localVector(sumPatchMomentsP_),
        coordSys.localVector(sumPatchMomentsV_),
        coordSys.localVector(sumInternalMoments_),
        momentFilePtr_()
    );

    if (crossSectionActive_)
    {
        for (label iplane = 0; iplane < nPlanes_; iplane++)
        {
            if (bWriteSecData_[iplane])
            {
                writeSectionDataFile(iplane,true,planeForcesPtrList_[iplane]());
                writeSectionDataFile(iplane,false,planeMomentsPtrList_[iplane]());
            }
        }

        // Write sectional integrated data
        writeSectionIntegratedDataFile(true,secForceFilePtr_());
        writeSectionIntegratedDataFile(false,secMomentFilePtr_());
        writeBendingMomentLog(maxBendLogPtr_());

    }
}

void Foam::functionObjects::sectionForces::writeIntegratedDataFile
(
    const vector& pres,
    const vector& vis,
    const vector& internal,
    OFstream& os
) const
{
    writeCurrentTime(os);

    writeValue(os, pres + vis + internal);
    writeValue(os, pres);
    writeValue(os, vis);

    if (porosity_)
    {
        writeValue(os, internal);
    }

    os  << endl;
}

void Foam::functionObjects::sectionForces::writeSectionIntegratedDataFile
(
    bool writeForce,
    OFstream& os
) const
{
    writeCurrentTime(os);

    if (writeForce) //force
    {
        for (label iplane = 0; iplane < nPlanes_; iplane++)
        {
            os << "(";
            writeValue(os, sumSectionForces_[iplane]);
            os << " )";
        }
    }
    else
    {
        for (label iplane = 0; iplane < nPlanes_; iplane++)
        {
            os << "(";
            writeValue(os, sumSectionMoments_[iplane]);
            os << " )";
        }
    }

    os  << endl;
}

void Foam::functionObjects::sectionForces::writeSectionDataFile
(
    label planeID,
    bool writeForce,
    OFstream& os
) const
{
    writeCurrentTime(os);

    if (writeForce) //force
    {
        for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
        {
            for (auto i = 0; i < gIntMidPoints_[planeID][patchi].size(); ++i)
            {
                os << "(";
                writeValue
                (
                    os, 
                    gSecForceP_[planeID][patchi][i] 
                    + gSecForceV_[planeID][patchi][i] 
                    + gSecForceI_[planeID][patchi][i]
                );
                os << " )";
            }
        }
    }
    else //moment
    {
        for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
        {
            for (auto i = 0; i < gIntMidPoints_[planeID][patchi].size(); ++i)
            {
                os << "(";
                writeValue
                (
                    os, 
                    gSecMomentP_[planeID][patchi][i] 
                    + gSecMomentV_[planeID][patchi][i] 
                    + gSecMomentI_[planeID][patchi][i]
                );
                os << " )";
            }
        }
    }

    os  << endl;
}

void Foam::functionObjects::sectionForces::logIntegratedData
(
    const string& descriptor,
    const vector& pres,
    const vector& vis,
    const vector& internal
) const
{
    if (!log)
    {
        return;
    }

    Log << "    Sum of " << descriptor.c_str() << nl
        << "        Total    : " << (pres + vis + internal) << nl
        << "        Pressure : " << pres << nl
        << "        Viscous  : " << vis << nl;

    if (porosity_)
    {
        Log << "        Porous   : " << internal << nl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::sectionForces::sectionForces
(
    const word& name,
    const Time& runTime,
    const dictionary& dict,
    bool readFields
)
:
    fvMeshFunctionObject(name, runTime, dict),
    writeFile(mesh_, name),
    sumPatchForcesP_(Zero),
    sumPatchForcesV_(Zero),
    sumPatchMomentsP_(Zero),
    sumPatchMomentsV_(Zero),
    sumInternalForces_(Zero),
    sumInternalMoments_(Zero),
    forceFilePtr_(),
    momentFilePtr_(),
    coordSysPtr_(nullptr),
    rhoRef_(VGREAT),
    pRef_(0),
    pName_("p"),
    UName_("U"),
    rhoName_("rho"),
    fDName_("fD"),
    directForceDensity_(false),
    porosity_(false),
    writeFields_(false),
    initialised_(false),
    coupler_(dict,mesh_),  //six DOF coupling
    secForceFilePtr_(),
    secMomentFilePtr_(),
    bendingMonitor_(name, runTime, dict)
{
    if (readFields)
    {
        read(dict);
        setCoordinateSystem(dict);
        Log << endl;
    }
}


Foam::functionObjects::sectionForces::sectionForces
(
    const word& name,
    const objectRegistry& obr,
    const dictionary& dict,
    bool readFields
)
:
    fvMeshFunctionObject(name, obr, dict),
    writeFile(mesh_, name),
    sumPatchForcesP_(Zero),
    sumPatchForcesV_(Zero),
    sumPatchMomentsP_(Zero),
    sumPatchMomentsV_(Zero),
    sumInternalForces_(Zero),
    sumInternalMoments_(Zero),
    forceFilePtr_(),
    momentFilePtr_(),
    coordSysPtr_(nullptr),
    rhoRef_(VGREAT),
    pRef_(0),
    pName_("p"),
    UName_("U"),
    rhoName_("rho"),
    fDName_("fD"),
    directForceDensity_(false),
    porosity_(false),
    writeFields_(false),
    initialised_(false),
    coupler_(dict,mesh_),  //six DOF coupling
    secForceFilePtr_(),
    secMomentFilePtr_(),
    bendingMonitor_(name, obr, dict)
{
    if (readFields)
    {
        read(dict);
        setCoordinateSystem(dict);
        Log << endl;
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::sectionForces::read(const dictionary& dict)
{
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

    if (!fvMeshFunctionObject::read(dict) || !writeFile::read(dict))
    {
        return false;
    }

    initialised_ = false;

    Info<< type() << ' ' << name() << ':' << endl;

    // Can also use pbm.indices(), but no warnings...
    patchIDs_ = pbm.patchSet(dict.get<wordRes>("patches")).sortedToc();
    nPatches_ = patchIDs_.size();

    dict.readIfPresent("directForceDensity", directForceDensity_);
    if (directForceDensity_)
    {
        // Optional name entry for fD
        if (dict.readIfPresent<word>("fD", fDName_))
        {
            Info<< "    fD: " << fDName_ << endl;
        }
    }
    else
    {
        // Optional field name entries
        if (dict.readIfPresent<word>("p", pName_))
        {
            Info<< "    p: " << pName_ << endl;
        }
        if (dict.readIfPresent<word>("U", UName_))
        {
            Info<< "    U: " << UName_ << endl;
        }
        if (dict.readIfPresent<word>("rho", rhoName_))
        {
            Info<< "    rho: " << rhoName_ << endl;
        }

        // Reference density needed for incompressible calculations
        if (rhoName_ == "rhoInf")
        {
            rhoRef_ = dict.getCheck<scalar>("rhoInf", scalarMinMax::ge(SMALL));
            Info<< "    Freestream density (rhoInf) set to " << rhoRef_ << endl;
        }

        // Reference pressure, 0 by default
        if (dict.readIfPresent<scalar>("pRef", pRef_))
        {
            Info<< "    Reference pressure (pRef) set to " << pRef_ << endl;
        }
    }

    dict.readIfPresent("porosity", porosity_);
    if (porosity_)
    {
        Info<< "    Including porosity effects" << endl;
    }
    else
    {
        Info<< "    Not including porosity effects" << endl;
    }

    writeFields_ = dict.getOrDefault("writeFields", false);
    if (writeFields_)
    {
        Info<< "    Fields will be written" << endl;
    }

    if (coupler_.active())
    {
        dict.lookup("CofRIsBodyCoM")>>bIsBodyCoM_;
    }

    // Cross section data

    crossSectionActive_ = true;
    const dictionary& sectionDict = dict.subDict("crossSectionData");

    sectionDict.lookup("startPoint") >> startP_;
    sectionDict.lookup("endPoint") >> startP_;

    // Retrieve the list of dictionaries from "surfaces"
    Foam::List<Foam::dictionary> surfacesList;
    sectionDict.lookup("planes") >> surfacesList;

    // Resize the planes_ list to match the number of surfaces
    planes_.resize(surfacesList.size());
    localCoordSystem_.resize(surfacesList.size());
    planeNames_.resize(surfacesList.size());
    planeMomentsPtrList_.resize(planeNames_.size());
    planeForcesPtrList_.resize(planeNames_.size());
    nPlanes_ = surfacesList.size();
    bWriteSecData_.resize(nPlanes_,false);

    // Initialize arrays
    resizeArrays(nPlanes_,patchIDs_.size());

    A_.resize(nPlanes_,1.0);
    B_.resize(nPlanes_,0.0);
    C_.resize(nPlanes_,0.0);
    D_.resize(nPlanes_,0.0);

    dPlanes_.resize(nPlanes_,0.0);
    dPlanes_[0] = 0;

    // Arrays of shear forces and bending moments
    shearForces_.resize(nPlanes_);
    bendingMoments_.resize(nPlanes_);

    // Sectional integrated data
    sumSectionForces_.resize(nPlanes_);
    sumSectionMoments_.resize(nPlanes_);

    // Iterate over the list of surfaces
    forAll(surfacesList, i)
    {
        const dictionary& surfDict = surfacesList[i];

        vector p, n, t;
        surfDict.lookup("point") >> p;
        surfDict.lookup("normal") >> n;
        surfDict.lookup("tangent") >> t;
        surfDict.lookup("name") >> planeNames_[i];
        surfDict.lookup("writeData") >> bWriteSecData_[i];

        n = n/mag(n);
        t = t/mag(t);

        // Create a plane and add it to the list
        planes_[i] = plane(p, n);

        // Create Cartesian coordinates system
        localCoordSystem_[i] = coordSystem::cartesian(planeNames_[i], p, t, n);

        Info << "Plane " << planeNames_[i] << ": \n"
        << "origin: " << localCoordSystem_[i].origin() << endl
        << "e1: " << localCoordSystem_[i].e1() << endl
        << "e2: " << localCoordSystem_[i].e2() << endl
        << "e3: " << localCoordSystem_[i].e3() << endl;

        findPlaneEqn(p, n, A_[i], B_[i], C_[i], D_[i]);
    }

    findIntersections();

    resizeGatheredArrays();

    gather3DArray(intMidPoints_, gIntMidPoints_);

    // Resize arrays to store forces and moments data
    resizeSectionsForcesMomentsArrays(nPlanes_,patchIDs_.size());

    // Monitor bending moment
    bendingMonitor_.prepare(localCoordSystem_);

    return true;
}


void Foam::functionObjects::sectionForces::calcForcesMoments()
{
    initialise();

    reset();

    //const point& origin = coordSysPtr_->origin();
    /* Because coordSysPtr_->origin() is fixed, the moment reference point
       is bkCofR_, couplingCoRWithDynamicObject() updates this point
       according to dynamic object's motion.
       Coordination axis is not updated coupled.
    */
    couplingCoRWithDynamicObject();

    if (directForceDensity_)
    {
        const auto& fD = lookupObject<volVectorField>(fDName_);
        const auto& fDb = fD.boundaryField();

        const auto& Sfb = mesh_.Sf().boundaryField();
        const auto& magSfb = mesh_.magSf().boundaryField();
        const auto& Cb = mesh_.C().boundaryField();

        label patchiLocal(0);
        for (const label patchi : patchIDs_)
        {
            const vectorField Md(Cb[patchi] - bkCofR_);

            // Pressure force = surfaceUnitNormal*(surfaceNormal & forceDensity)
            const vectorField fP
            (
                Sfb[patchi]/magSfb[patchi]
               *(
                    Sfb[patchi] & fDb[patchi]
                )
            );

            // Viscous force (total force minus pressure fP)
            const vectorField fV(magSfb[patchi]*fDb[patchi] - fP);

            addToPatchFields(patchi, Md, fP, fV);

            //- Porous force
            const vectorField fPorous(Md.size(), Zero);

            //applyBins(Md, fP, fV, fPorous, mesh_.C().boundaryField()[patchi]);

            if (crossSectionActive_)
            {
                const vectorField fPPerUnitArea(fP/magSfb[patchi]);

                const vectorField fVPerUnitArea(fV/magSfb[patchi]);

                calcForcesMomentsOnSections(patchiLocal, Md, fPPerUnitArea, fVPerUnitArea, fPorous);
            }
        
            patchiLocal++;
        }
    }
    else
    {
        const auto& p = lookupObject<volScalarField>(pName_);
        const auto& pb = p.boundaryField();

        const auto& Sfb = mesh_.Sf().boundaryField();
        const auto& Cb = mesh_.C().boundaryField();
        const auto& magSfb = mesh_.magSf().boundaryField();

        const auto& U = lookupObject<volVectorField>(UName_);
        tmp<volTensorField> tgradU = fvc::grad(U);
        const volTensorField& gradU = tgradU();
        const auto& gradUb = gradU.boundaryField();

        // Scale pRef by density for incompressible simulations
        const scalar rhoRef = rho(p);
        const scalar pRef = pRef_/rhoRef;

        label patchiLocal(0);
        for (const label patchi : patchIDs_)
        {
            const vectorField Md(Cb[patchi] - bkCofR_);

            const vectorField fP(rhoRef*Sfb[patchi]*(pb[patchi] - pRef));

            const vectorField fV
            (
                Sfb[patchi] & devRhoReff(gradUb[patchi], patchi)
            );

            addToPatchFields(patchi, Md, fP, fV);

            //- Porous force
            const vectorField fPorous(Md.size(), Zero);

            //applyBins(Md, fP, fV, fPorous, mesh_.C().boundaryField()[patchi]);

            if (crossSectionActive_)
            {
                const vectorField fPPerUnitArea(fP/magSfb[patchi]);

                const vectorField fVPerUnitArea(fV/magSfb[patchi]);

                calcForcesMomentsOnSections(patchiLocal, Md, fPPerUnitArea, fVPerUnitArea, fPorous);
            }

            patchiLocal++;
        }
    }

    if (porosity_)
    {
        const auto& U = lookupObject<volVectorField>(UName_);
        const volScalarField rho(this->rho());
        const volScalarField mu(this->mu());

        const UPtrList<const porosityModel> models
        (
            obr_.csorted<porosityModel>()
        );

        if (models.empty())
        {
            WarningInFunction
                << "Porosity effects requested, "
                << "but no porosity models found in the database"
                << endl;
        }

        for (const porosityModel& mdl : models)
        {
            // Non-const access required if mesh is changing
            auto& pm = const_cast<porosityModel&>(mdl);

            const vectorField fPTot(pm.force(U, rho, mu));

            const labelList& cellZoneIDs = pm.cellZoneIDs();

            for (const label zonei : cellZoneIDs)
            {
                const cellZone& cZone = mesh_.cellZones()[zonei];

                const vectorField d(mesh_.C(), cZone);
                const vectorField fP(fPTot, cZone);
                const vectorField Md(d - bkCofR_);

                addToInternalField(cZone, Md, fP);

                const vectorField fDummy(Md.size(), Zero);

                //applyBins(Md, fDummy, fDummy, fP, d);
            }
        }
    }

    reduce(sumPatchForcesP_, sumOp<vector>());
    reduce(sumPatchForcesV_, sumOp<vector>());
    reduce(sumPatchMomentsP_, sumOp<vector>());
    reduce(sumPatchMomentsV_, sumOp<vector>());
    reduce(sumInternalForces_, sumOp<vector>());
    reduce(sumInternalMoments_, sumOp<vector>());

    gather3DArray(secForceP_, gSecForceP_);
    gather3DArray(secForceV_, gSecForceV_);
    gather3DArray(secForceI_, gSecForceI_);
    gather3DArray(secMomentP_, gSecMomentP_);
    gather3DArray(secMomentV_, gSecMomentV_);
    gather3DArray(secMomentI_, gSecMomentI_);

    // Calculate sectional integrated forces and moments
    calcSectionalIntegratedForcesMoments();

    // Monitor bending moement
    bendingMonitor_.getCurrentTime(time_.value());
    bendingMonitor_.execute
    (
        bendingMoments_,
        gMaxBending_,
        gMaxScalarBending_,
        gMaxBendingLoc_,
        lMaxBending_,
        lMaxScalarBending_,
        lMaxBendingLoc_
    );


}


void Foam::functionObjects::sectionForces::calcSectionalIntegratedForcesMoments()
{
    for (label iplane = 0; iplane < nPlanes_; iplane++)
    {
        vector sumForce(0,0,0);
        vector sumMoment(0,0,0);
        for (label patchi = 0; patchi < patchIDs_.size(); ++patchi)
        {
            for (label i = 0; i < gIntMidPoints_[iplane][patchi].size(); ++i)
            {
                sumForce = sumForce + gSecForceP_[iplane][patchi][i]
                + gSecForceV_[iplane][patchi][i]
                + gSecForceI_[iplane][patchi][i];

                sumMoment = sumMoment + gSecMomentP_[iplane][patchi][i]
                + gSecMomentV_[iplane][patchi][i]
                + gSecMomentI_[iplane][patchi][i];
            }
        }

        sumSectionForces_[iplane] = sumForce;
        sumSectionMoments_[iplane] = sumMoment;

        // Calculate shear forces
        // Get the transformation tensor from global to local
        const tensor& R = localCoordSystem_[iplane].R();

        // Project sumForce onto the local coordinate system
        shearForces_[iplane] = R & sumForce;
    }

    // Calculate bending moment
    bendingMoments_[0].x() = 0;
    bendingMoments_[0].y() = 0;
    bendingMoments_[0].z() = 0;
    for (label iplane = 1; iplane < nPlanes_; iplane++)
    {
        List<scalar> xLeft(iplane+1,0);
        List<scalar> ft1Left(iplane+1,0);
        List<scalar> ft2Left(iplane+1,0);

        xLeft[0] = dPlanes_[0];
        ft1Left[0] = shearForces_[0].y();
        ft2Left[0] = shearForces_[0].z();
        for (label n = 1; n < iplane+1; n++)
        {
            xLeft[n] = xLeft[n-1] + dPlanes_[n];

            // x force component is normal to the plane and causes no bending moment
            ft1Left[n] = shearForces_[n].y();
            ft2Left[n] = shearForces_[n].z();
        }

        bendingMoments_[iplane].x() = 0; // no bending moment around normal axis
        bendingMoments_[iplane].y() = simpson(ft2Left,xLeft); //tangential component 1 causes moment around tangential2 axis
        bendingMoments_[iplane].z() = simpson(ft1Left,xLeft); //tangential component 2 causes moment around tangential1 axis
    }
}


Foam::vector Foam::functionObjects::sectionForces::forceEff() const
{
    return sumPatchForcesP_ + sumPatchForcesV_ + sumInternalForces_;
}


Foam::vector Foam::functionObjects::sectionForces::momentEff() const
{
    return sumPatchMomentsP_ + sumPatchMomentsV_ + sumInternalMoments_;
}


bool Foam::functionObjects::sectionForces::execute()
{
    calcForcesMoments();

    Log << type() << " " << name() << " write:" << nl;

    const auto& coordSys = coordSysPtr_();

    const auto localFp(coordSys.localVector(sumPatchForcesP_));
    const auto localFv(coordSys.localVector(sumPatchForcesV_));
    const auto localFi(coordSys.localVector(sumInternalForces_));

    logIntegratedData("forces", localFp, localFv, localFi);

    const auto localMp(coordSys.localVector(sumPatchMomentsP_));
    const auto localMv(coordSys.localVector(sumPatchMomentsV_));
    const auto localMi(coordSys.localVector(sumInternalMoments_));

    logIntegratedData("moments", localMp, localMv, localMi);

    setResult("pressureForce", localFp);
    setResult("viscousForce", localFv);
    setResult("internalForce", localFi);
    setResult("pressureMoment", localMp);
    setResult("viscousMoment", localMv);
    setResult("internalMoment", localMi);

    return true;
}

bool Foam::functionObjects::sectionForces::write()
{
    if (writeToFile())
    {
        Log << "    writing force and moment files." << endl;

        createIntegratedDataFiles();
        writeIntegratedDataFiles();
        //writeBins();
    }

    if (writeFields_)
    {
        Log << "    writing force and moment fields." << endl;

        force().write();
        moment().write();
    }

    Log << endl;

    return true;
}

// Member functions to calculate forces and moments on cross sections

void Foam::functionObjects::sectionForces::findIntersections()
{
    // Get the boundary mesh
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();

    for (int n = 0; n < nPlanes_; n++)
    {
        // Calculate distance between the planes
        if (n > 0)
        {
            point O0 = planes_[n-1].origin();
            dPlanes_[n] = 
            mag(A_[n] * O0.x() + B_[n] * O0.y() + C_[n] * O0.z() + D_[n])
            /
            sqrt(A_[n] * A_[n] + B_[n] * B_[n] + C_[n] * C_[n]);
        }

        // Loop over each patch of interest
        label patchiLocal(0);
        for (const label patchi : patchIDs_)
        {
            const polyPatch& patch = pbm[patchi];

            // Get the global face list for the patch
            //const labelList& globalFaceIDs = patch.faceCells();

            // Loop over faces in the patch
            forAll(patch, faceI)
            {
                // Get the global face ID
                //label globalFaceID = globalFaceIDs[faceI];

                const face& f = patch[faceI];
                point I1(GREAT,GREAT,GREAT), I2(GREAT,GREAT,GREAT);
                label numIntersections = 0;

                // Loop over the edges of the face
                for (label vertexI = 0; vertexI < f.size(); ++vertexI)
                {
                    point P0 = mesh_.points()[f[vertexI]];
                    point P1 = mesh_.points()[f[(vertexI + 1) % f.size()]];

                    point I(GREAT,GREAT,GREAT);

                    scalar indicator=intersectEdgeWithPlane(P0, P1, A_[n], B_[n], C_[n], D_[n], I);
                    if (indicator != 0 && numIntersections <2) // has intersection
                    {
                        if (indicator == 2) // Entire edge lies on the plane
                        {
                            numIntersections = 2;
                            I1 = P0;
                            I2 = P1;
                        }
                        else if (indicator == 1) // Single point intersection
                        {
                            if (numIntersections == 0)
                            {
                                I1 = I;
                            }
                            else if (numIntersections == 1)
                            {
                                I2 = I;
                            }

                            ++numIntersections;   
                        }
                    }
                }

                // Process intersection data if the face has valid intersections
                if (numIntersections == 2)
                {
                    // Count number of mid-intersections
                    numOfMidIntersecs_[n][patchiLocal]++;

                    // Compute the midpoint and length of the intersected segment
                    point midpoint = (I1 + I2) / 2.0;
                    scalar length = mag(I2 - I1);

                    // Store the data
                    intFaceIDs_[n][patchiLocal].push_back(faceI);
                    intMidPoints_[n][patchiLocal].push_back(midpoint);
                    intLengths_[n][patchiLocal].push_back(length);
                }
            }

            label numIntersec = numOfMidIntersecs_[n][patchiLocal];
            reduce(numIntersec, sumOp<label>());   
            numOfMidIntersecs_[n][patchiLocal] = numIntersec;

            patchiLocal++;
        }
    }
}

void Foam::functionObjects::sectionForces::findPlaneEqn
(
    const vector& p,
    const vector& n,
    scalar& A,
    scalar& B,
    scalar& C,
    scalar& D
)
{
    // Normal vector components
    A = n.x();
    B = n.y();
    C = n.z();

    // Point on the plane
    scalar x0 = p.x();
    scalar y0 = p.y();
    scalar z0 = p.z();

    // Calculate D
    D = -(A * x0 + B * y0 + C * z0);
}

// Function to calculate intersection between a line segment and a plane
Foam::label Foam::functionObjects::sectionForces::intersectEdgeWithPlane
(
    const point& P0,          // Start of the segment
    const point& P1,          // End of the segment
    const scalar A,           // Plane coefficients
    const scalar B,
    const scalar C,
    const scalar D,
    point& I                  // Intersection point (output)
)
{
    // Calculate the signed distances of P0 and P1 from the plane
    scalar d0 = A * P0.x() + B * P0.y() + C * P0.z() + D;
    scalar d1 = A * P1.x() + B * P1.y() + C * P1.z() + D;

    // Check parallel
    vector dir = P1 - P0;
    scalar tDenominator = A * dir.x() + B * dir.y() + C * dir.z();

    if (mag(tDenominator) < SMALL) // Line is parallel to the plane
    {
        if (mag(d0) < SMALL && mag(d1) < SMALL)
        {
            // The line segment lies on the plane
            return 2; // Both points are on the plane
        }
        else
        {
            // The line segment is parallel but not on the plane
            return 0; // No intersection
        }
    }
    
    if (d0 * d1 > 0)
    {
        // No intersection if both distances have the same sign
        return 0;
    }
    
    // Calculate the t parameter for the line-plane intersection
    scalar t = -(A * P0.x() + B * P0.y() + C * P0.z() + D) / tDenominator;

    // Check if the intersection lies within the line segment
    if (t >= 0.0 && t <= 1.0)
    {
        I = P0 + t * dir; // Calculate the intersection point
        return 1;         // One intersection
    }

    // Intersection is outside the segment bounds
    return 0;
}

void Foam::functionObjects::sectionForces::printIntersections(label n) const
{
    Info << "Intersections information:" << nl;
    Info << "Plane " << n << ":" << nl;
    label nIntersect = 0;

    for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
    {
        nIntersect += intFaceIDs_[n][patchi].size();
    }

    Pout << "Number of intersection points: " << nIntersect << nl;

    for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
    {
        Pout << "---------------Patch " << patchi << ":---------------" << nl;
        for (auto i = 0; i < intFaceIDs_[n][patchi].size(); ++i)
        {
            Pout << "  Face ID: " << intFaceIDs_[n][patchi][i]
                << " Mid-point: " << intMidPoints_[n][patchi][i]
                << " Length: " << intLengths_[n][patchi][i] << nl;
        }
    }
}

void Foam::functionObjects::sectionForces::resizeArrays(label nPlanes, label nPatches)
{
    // Resize for known dimensions: planes and patches
    intFaceIDs_.resize(nPlanes);
    intMidPoints_.resize(nPlanes);
    intLengths_.resize(nPlanes);
    for (int i = 0; i < nPlanes; ++i)
    {
        intFaceIDs_[i].resize(nPatches);
        intMidPoints_[i].resize(nPatches);
        intLengths_[i].resize(nPatches);
        for (int j = 0; j < nPatches; ++j)
        {
            intFaceIDs_[i][j].resize(0);
            intMidPoints_[i][j].resize(0);
            intLengths_[i][j].resize(0);
        }
    }

    numOfMidIntersecs_.resize(nPlanes);
    for (int i = 0; i < nPlanes; ++i) 
    {
        numOfMidIntersecs_[i].resize(nPatches,0);
    }
}

void Foam::functionObjects::sectionForces::resizeSectionsForcesMomentsArrays(label nPlanes, label nPatches)
{
    secForceP_.resize(nPlanes);
    secForceV_.resize(nPlanes);
    secForceI_.resize(nPlanes);
    secMomentP_.resize(nPlanes);
    secMomentV_.resize(nPlanes);
    secMomentI_.resize(nPlanes);

    for (int i = 0; i < nPlanes; ++i) 
    {
        secForceP_[i].resize(nPatches);
        secForceV_[i].resize(nPatches);
        secForceI_[i].resize(nPatches);
        secMomentP_[i].resize(nPatches);
        secMomentV_[i].resize(nPatches);
        secMomentI_[i].resize(nPatches);
        for (int j = 0; j < nPatches; ++j) 
        {
            label nIntSec(intFaceIDs_[i][j].size());
            secForceP_[i][j].resize(nIntSec);
            secForceV_[i][j].resize(nIntSec);
            secForceI_[i][j].resize(nIntSec);
            secMomentP_[i][j].resize(nIntSec);
            secMomentV_[i][j].resize(nIntSec);
            secMomentI_[i][j].resize(nIntSec);
        }
    }
}

void Foam::functionObjects::sectionForces::calcForcesMomentsOnSections
(
    label patchiLocal,
    const vectorField& Md,
    const vectorField& fPPerUnitA,
    const vectorField& fVPerUnitA,
    const vectorField& fIPerUnitA
)
{
    for (int i = 0; i < nPlanes_; ++i) 
    {
        for (int n = 0; n < intFaceIDs_[i][patchiLocal].size(); ++n)
        {
            label localFaceID = intFaceIDs_[i][patchiLocal][n];
            scalar l = intLengths_[i][patchiLocal][n];
            secForceP_[i][patchiLocal][n] = fPPerUnitA[localFaceID]*l;
            secForceV_[i][patchiLocal][n] = fVPerUnitA[localFaceID]*l;
            secForceI_[i][patchiLocal][n] = fIPerUnitA[localFaceID]*l;

            secMomentP_[i][patchiLocal][n] = Md[localFaceID]^secForceP_[i][patchiLocal][n];
            secMomentV_[i][patchiLocal][n] = Md[localFaceID]^secForceV_[i][patchiLocal][n];
            secMomentI_[i][patchiLocal][n] = Md[localFaceID]^secForceI_[i][patchiLocal][n];
        }
    }
}

void Foam::functionObjects::sectionForces::printIntersectionForces(label n) const
{
    Info << "Intersections information:" << nl;
    Info << "Plane " << n << ":" << nl;

    for (auto patchi = 0; patchi < patchIDs_.size(); ++patchi)
    {
        Pout << "---------------Patch " << patchi << ":---------------" << nl;
        for (auto i = 0; i < intFaceIDs_[n][patchi].size(); ++i)
        {
            Pout << "  FP: " << mag(secForceP_[n][patchi][i]) << nl;
                //<< " FV: " << secForceV_[n][patchi][i]
                //<< " MP: " << secMomentP_[n][patchi][i]
                //<< " MV: " << secMomentV_[n][patchi][i] << nl;
        }
    }
}

void Foam::functionObjects::sectionForces::resizeGatheredArrays()
{
    // Resize for known dimensions: planes and patches    
    gIntMidPoints_.resize(nPlanes_);
    gSecForceP_.resize(nPlanes_);
    gSecForceV_.resize(nPlanes_);
    gSecForceI_.resize(nPlanes_);
    gSecMomentP_.resize(nPlanes_);
    gSecMomentV_.resize(nPlanes_);
    gSecMomentI_.resize(nPlanes_);

    for (int i = 0; i < nPlanes_; ++i)
    {
        gIntMidPoints_[i].resize(nPatches_);
        gSecForceP_[i].resize(nPatches_);
        gSecForceV_[i].resize(nPatches_);
        gSecForceI_[i].resize(nPatches_);
        gSecMomentP_[i].resize(nPatches_);
        gSecMomentV_[i].resize(nPatches_);
        gSecMomentI_[i].resize(nPatches_);
        for (int j = 0; j < nPatches_; ++j)
        {
            scalar numIntersec = numOfMidIntersecs_[i][j];
            gIntMidPoints_[i][j].resize(numIntersec);
            gSecForceP_[i][j].resize(numIntersec);
            gSecForceV_[i][j].resize(numIntersec);
            gSecForceI_[i][j].resize(numIntersec);
            gSecMomentP_[i][j].resize(numIntersec);
            gSecMomentV_[i][j].resize(numIntersec);
            gSecMomentI_[i][j].resize(numIntersec);
        }
    }
}

void Foam::functionObjects::sectionForces::gather3DArray(List<List<List<vector>>>& input, List<List<List<vector>>>& gatheredArray)
{
    for (int i = 0; i < nPlanes_; ++i)
    {
        for (int j = 0; j < nPatches_; ++j)
        {
            List<List<vector>> gatheredProcRank;
            gatheredProcRank.resize(Pstream::nProcs());
            gatheredProcRank[Pstream::myProcNo()] = input[i][j];

            Pstream::gatherList(gatheredProcRank);
            Pstream::scatterList(gatheredProcRank);

            // Append gathered data to final procRankFinal list
            label counter = 0;
            for(label iProc=0; iProc<Pstream::nProcs(); iProc++)
            {
                for (label iPoint=0; iPoint<gatheredProcRank[iProc].size(); iPoint++)
                {
                    gatheredArray[i][j][counter] = gatheredProcRank[iProc][iPoint];
                    counter++;
                }
            }
        }
    }
}

void Foam::functionObjects::sectionForces::couplingCoRWithDynamicObject()
{
    // Update CoR accoording to dynamic motion of the coupled object
    if (coupler_.active())
    {
        if (bIsBodyCoM_)
        {
            coupler_.getBodyCoM(bkCofR_);
        }
        else
        {
            // Update
            vector O(0.0,0.0,0.0);

            // For points
            coupler_.updateByTimeStep
            (
                bkCofR_,
                true,   // translate it according to dynamic body CoR
                true,   // rotate it around to dynamic body CoR
                false,  // use default CoR center to rotate
                O // place holder
            );

            coupler_.storeCurrentMotionState();
        }
        
        Info << nl
                << "6-DoF coupler outputs:" << nl
                << "    New origin                = " << bkCofR_ << endl;

        // Update local coordinate systems of all sections
        /*
        for (int i = 0; i < nPlanes_; ++i)
        {

        }
        */
    }
}

Foam::scalar Foam::functionObjects::sectionForces::simpson(const List<scalar>& fx, const List<scalar>& x)
{
    label n = fx.size();
    if (n < 2 || n != x.size())
    {
        FatalErrorInFunction
            << "Invalid input size for Simpson integration." << exit(FatalError);
    }

    scalar result = 0.0;

    if (n % 2 == 1 && n >= 3)
    {
        // Use Simpson's rule for odd number of points
        for (label i = 0; i < n - 2; i += 2)
        {
            scalar h = x[i+2] - x[i];
            result += (h / 6.0) * (fx[i] + 4*fx[i+1] + fx[i+2]);
        }
    }
    else if (n == 2)
    {
        // Use trapezoidal rule as fallback
        scalar h = x[1] - x[0];
        result += 0.5 * h * (fx[0] + fx[1]);
    }
    else
    {
        // Mixed approach if even number of intervals
        for (label i = 0; i < n - 2; i += 2)
        {
            scalar h = x[i+2] - x[i];
            result += (h / 6.0) * (fx[i] + 4*fx[i+1] + fx[i+2]);
        }

        // Handle the last interval with trapezoidal rule
        scalar h = x[n-1] - x[n-2];
        result += 0.5 * h * (fx[n-2] + fx[n-1]);
    }

    return result;
}

void Foam::functionObjects::sectionForces::writeBendingMomentLogHeader
(
    const word& header,
    OFstream& os
) const
{
    const auto& coordSys = coordSysPtr_();
    const auto vecDesc = [](const word& root)->string
    {
        return root + "_x " + root + "_y " + root + "_z";
    };
    writeHeader(os, header);
    writeCommented(os, "Time");
    writeTabbed(os, vecDesc("localLocation"));
    writeTabbed(os, vecDesc("localValue"));
    writeTabbed(os, vecDesc("globalLocation"));
    writeTabbed(os, vecDesc("globalValue"));
    writeCommented(os, "ScalarLocalValue");
    writeCommented(os, "ScalarGlobalValue");

    os  << endl;
}

void Foam::functionObjects::sectionForces::writeBendingMomentLog
(
    OFstream& os
) const
{
    writeCurrentTime(os);

    writeValue(os, lMaxBendingLoc_);
    writeValue(os, lMaxBending_);
    writeValue(os, gMaxBendingLoc_);
    writeValue(os, gMaxBending_);
    writeValue(os, lMaxScalarBending_);
    writeValue(os, gMaxScalarBending_);

    os  << endl;
}
// ************************************************************************* //
