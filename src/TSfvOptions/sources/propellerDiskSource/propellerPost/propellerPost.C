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

#include "propellerPost.H"
#include "fvMesh.H"
#include "cylindricalCS.H"
#include "fileName.H"
#include "OSspecific.H"

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::fv::propellerPost::propellerPost
(
	const dictionary& propDict,
    const fvMesh& mesh,
    labelList& cells
)
:
	bPostObjActive_(checkActive(propDict)),

	//Declare post items
	probeObj_(propDict,mesh,cells,bPostObjActive_),
	wFieldObj_(propDict,mesh,cells,bPostObjActive_)
{
	//read(propDict);

	if (active())
	{
		// Make post folder
		fileName outputDir = mesh.time().constant()/"propellerPost";
		Foam::mkDir(outputDir);

		//Set neccessary parameters for post
		probeObj_.setCoordSys(coordSys_);
		wFieldObj_.setCoordSys(coordSys_);
	}
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fv::propellerPost::read(const dictionary& propDict)
{
	bPostObjActive_ = propDict.lookupOrDefault
	(
		"monitor",
		false
	);
}

void Foam::fv::propellerPost::setCoordSys(coordSystem::cylindrical coordSys)
{
    coordSys_ = coordSys;
}

bool Foam::fv::propellerPost::active() const
{
	return bPostObjActive_;
}

void Foam::fv::propellerPost::initialize()
{
	// This function is used to initialize post objects

	// Wake probe post function
	if (probeObj_.active())
	{
		// Set coordinates system
		probeObj_.setCoordSys(coordSys_);
		// Generate a list of probing points
		probeObj_.generateProbePointCoord();
		// Generate a list of probing cells from probing points list
		probeObj_.genListProbeCells();
		// Make folder
		probeObj_.makeFolder();
	}

	// Wake field post function
	if (wFieldObj_.active())
	{
		// Set coordinates system
		wFieldObj_.setCoordSys(coordSys_);
		// Generate a list of probing cells
		wFieldObj_.genListProbeCells();
	}
}

void Foam::fv::propellerPost::execute(coordSystem::cylindrical coordSys)
{
	// This function is used to execute post objects

	// Note! always update coordinate systems before doing any post process
	// because due to dynamic motion of ship, the coordinate system may be changed

	setCoordSys(coordSys);

	// Wake probe post function
	if (probeObj_.active())
	{
		probeObj_.setCoordSys(coordSys);
		probeObj_.execute();
	}

	// Wake field post function
	if (wFieldObj_.active())
	{
		wFieldObj_.setCoordSys(coordSys);
		wFieldObj_.execute();
	}
}

// ************************************************************************* //
