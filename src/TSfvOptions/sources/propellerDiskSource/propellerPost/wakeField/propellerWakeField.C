/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
	\\  /    A nd           | www.openfoam.com
	 \\/     M anipulation  |
-------------------------------------------------------------------------------
	Copyright (C) 2012-2017 OpenFOAM Foundation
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

#include "propellerWakeField.H"
#include "cylindricalCS.H"
#include "fvMesh.H"
#include "fvCFD.H"
#include "IFstream.H"
#include "syncTools.H"
#include <cmath>
#include "fileName.H"
#include "OSspecific.H"
// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::fv::propellerWakeField::propellerWakeField
(
	const dictionary& propDict,
    const fvMesh& mesh,
    labelList& cells,
    bool bPostObjActive
)
:
    bPostObjActive_ (bPostObjActive),
	mesh_(mesh),
	cells_(cells)
{
    if (bPostObjActive_)
    {
	    read(propDict);
    }
    else
    {
        bPost_ = false;
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fv::propellerWakeField::setCoordSys(coordSystem::cylindrical coordSys)
{
    coordSys_ = coordSys;
}

void Foam::fv::propellerWakeField::read(const dictionary& propDict)
{
    // Read URef and diameter from propDict
    propDict.readEntry("URef", URef_);

    // Lookup settings from propellerMonitorDict
    IOobject dictIO
    (
        "propellerMonitorDict",
        mesh_.time().constant(),
        mesh_,
        IOobject::MUST_READ
    );

    // Initialise the dictionary object
    dictionary dict = IOdictionary(dictIO);

    bPost_ = dict.lookupOrDefault
    (
        postName_,
        false
    );

    if (bPost_)
    {
        const dictionary& postDict
        (
            dict.subDict(postName_+"Settings")
        );

        postDict.lookup("velocityField") >> UName_;
        dist_ = readScalar(postDict.lookup
        (
            "distance"
        ));

        bWriteByControlDict_ = postDict.lookupOrDefault
        (
            "writeByControlDict",
            false
        );

        if (!bWriteByControlDict_)
        {
            writeInterval_ = readScalar(postDict.lookup
            (
                "writeInterval"
            ));

            readfvSolutionDict();
        }
    }
}

void Foam::fv::propellerWakeField::readfvSolutionDict()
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
}

bool Foam::fv::propellerWakeField::active() const
{
	return bPost_;
}

void Foam::fv::propellerWakeField::genListProbeCells()
{
    if (bPost_)
    {
        Info<< postName_ << " write:" << nl;
        Info<< "    Find probe cells using distance = " << dist_ << " [m]" << endl << endl;

        List<label> procRank;
        procRank.resize(cells_.size(), -1);

        point temp(0, 0, 0);
        List<point> probeCoords;
        probeCoords.resize(cells_.size(),temp);

        // Calculate probe point coordinates of probe cells
        forAll(cells_, i)
        {
            procRank[i] = Pstream::myProcNo();

            // Global cell ID
            const label celli = cells_[i];

            // Get cell center of current cell
            const vector CP = mesh_.C()[celli];

            // Determine locations of probing points 
            const point probePt
            (
                CP.x()+dist_*coordSys_.e3().x(),
                CP.y()+dist_*coordSys_.e3().y(),
                CP.z()+dist_*coordSys_.e3().z()
            );

            // Store coordinates
            probeCoords[i] = probePt;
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

        // Gather probeCoords
        List<List<point>> gatheredProbeCoords(Pstream::nProcs());
        gatheredProbeCoords[Pstream::myProcNo()] = probeCoords;

        Pstream::gatherList(gatheredProbeCoords);
        Pstream::scatterList(gatheredProbeCoords);

        // Append gathered data to probeCoordsAFinal and probeCoordsFFinal list
        List<point> probeCoordsFinal;
        for(label iProc=0; iProc<Pstream::nProcs(); iProc++)
        {
            for (label i=0; i<gatheredProbeCoords[iProc].size(); i++)
            {
                probeCoordsFinal.push_back(gatheredProbeCoords[iProc][i]);
            }
        }

        // Find probe cells
        // Lists of probe cells
        List<label> probeCellList;
        probeCellList.resize(procRankFinal.size(),-2);
        
        //Lists of processors where probe cell is found
        List<label> procFoundList;
        procFoundList.resize(procRankFinal.size(),-2);

        for (label iPt=0; iPt < procRankFinal.size(); iPt++)
        {
            // Find cell
            label probeCell = mesh_.findCell(probeCoordsFinal[iPt]);

            // Mark processor where cells are found
            label found(-1);

            if (probeCell != -1)
                found = Pstream::myProcNo();

            reduce(probeCell, maxOp<label>());
            reduce(found, maxOp<label>());

            // Store data
            probeCellList[iPt] = probeCell;
            procFoundList[iPt] = found;

            // Each processor gets its own final data
            if (Pstream::myProcNo() == procRankFinal[iPt])
            {
                probeCells_.push_back(probeCellList[iPt]);
                procRankFound_.push_back(procFoundList[iPt]);
            }
        }

        // Debug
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
            probingCells[probeCells_[i]] = 1;
        }
        probingCells.write();
        */
    }
}

void Foam::fv::propellerWakeField::execute()
{
    if (bWriteByControlDict_)
    {
        if (mesh_.time().writeTime())
        {
            this->calculate();
        }
    }
    else
    {
        //Only do post process and write the result of the last outerCorrector
        if (pimpleCounter_ >= nMaximumOuterCorrector_-1)
        {
            currentTime_ += mesh_.time().deltaTValue();

            if (currentTime_ >= writeInterval_)
            {
                calculate();
                    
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

void Foam::fv::propellerWakeField::calculate() const
{
    // Access field U to calculate wake fraction
    const volVectorField& U = mesh_.lookupObject<volVectorField>(UName_);

    volScalarField wakeField
    (
        IOobject
        (
            "wakeField",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ
        ),
        mesh_,
        dimensionedScalar("wakeField", dimVelocity, Zero)
    );

    // Wake field calculation
    wakeField = mag(U & coordSys_.e3())/mag(URef_);

    // Smooth wake at disk position
    forAll(cells_, i)
    {
        const label celli = cells_[i];
        wakeField[celli] = wakeField[probeCells_[i]];
    }
    
    Info<< postName_ << " write:" << nl;
    Info<< "    Writing wake field." << endl << endl;
    wakeField.write();
}
// ************************************************************************* //
