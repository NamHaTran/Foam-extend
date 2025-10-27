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

#include "propellerWakeProbe.H"
#include "cylindricalCS.H"
#include "fvMesh.H"
#include "fvCFD.H"
#include "IFstream.H"
#include "syncTools.H"
#include <string>
#include <cmath>
#include "fileName.H"
#include "OSspecific.H"
#include <algorithm>
// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::fv::propellerWakeProbe::propellerWakeProbe
(
	const dictionary& propDict,
    const fvMesh& mesh,
    labelList& cells,
    bool bPostObjActive
)
:
	propellerWakeField(propDict,mesh,cells,bPostObjActive)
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

void Foam::fv::propellerWakeProbe::read(const dictionary& propDict)
{
    propDict.readEntry("diameterRef", R_);
    R_ = R_/2;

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
        const dictionary& wakeProbeDict
        (
            dict.subDict(postName_+"Settings")
        );

        RList_ = wakeProbeDict.lookup("rRList");

        step_ = readScalar(wakeProbeDict.lookup
        (
            "step"
        ));
        // Convert to radian
        step_ = step_*M_PI/180;
    }
}

void Foam::fv::propellerWakeProbe::generateProbePointCoord()
{
    label nAnnu = RList_.size();
    vector Oz(0,0,1);

    for (int n = 0; n < nAnnu; n++)
    {
        std::vector<point> temp;
        listPoints_.push_back(temp);

        std::vector<scalar> tempScalar;
        angle_.push_back(tempScalar);

        scalar theta = 0;

        // Loop over a radius
        while (theta<=2*M_PI)
        {
            angle_[n].push_back(theta);

            // Generate point at global coordinates system
            scalar r = RList_[n]*R_;
            scalar x = r*cos(theta);
            scalar y = r*sin(theta);
            scalar z = dist_; //+ is at the front of propeller

            // Translate point to local coordinate system at disk
            x += coordSys_.origin().x();
            y += coordSys_.origin().y();
            z += coordSys_.origin().z();

            // Declare temporary point
            point p(x,y,z);

            // Rotate
            vector rotAxis = Oz^coordSys_.e3();
            // Angle of rotation is the angle of propeller axis and Oz
            scalar angle = acos(
                dot(Oz,coordSys_.e3())/(mag(coordSys_.e3())*mag(Oz))
                );
            
            rotatePoint(p,coordSys_.origin(),rotAxis,angle);

            listPoints_[n].push_back(p);

            //Info << "Point " << p << endl;

            theta += step_;
        }
    }
}

//- Rotate vector
void Foam::fv::propellerWakeProbe::rotatePoint
(
    point& pointToRotate,
	point rotationPoint,
	vector axis,
	scalar radians
)
{
    // Declare and define the rotation matrix (from SOWFA)
    tensor RM;
    scalar angle = radians;
    RM.xx() = Foam::sqr(axis.x())
            + (1.0 - Foam::sqr(axis.x())) * Foam::cos(angle);
    RM.xy() = axis.x() * axis.y()
            * (1.0 - Foam::cos(angle)) - axis.z() * Foam::sin(angle);
    RM.xz() = axis.x() * axis.z()
            * (1.0 - Foam::cos(angle)) + axis.y() * Foam::sin(angle);
    RM.yx() = axis.x() * axis.y()
            * (1.0 - Foam::cos(angle)) + axis.z() * Foam::sin(angle);
    RM.yy() = Foam::sqr(axis.y())
            + (1.0 - Foam::sqr(axis.y())) * Foam::cos(angle);
    RM.yz() = axis.y() * axis.z()
            * (1.0 - Foam::cos(angle)) - axis.x() * Foam::sin(angle);
    RM.zx() = axis.x() * axis.z()
            * (1.0 - Foam::cos(angle)) - axis.y() * Foam::sin(angle);
    RM.zy() = axis.y() * axis.z()
            * (1.0 - Foam::cos(angle)) + axis.x() * Foam::sin(angle);
    RM.zz() = Foam::sqr(axis.z())
            + (1.0 - Foam::sqr(axis.z())) * Foam::cos(angle);

    // Rotation matrices make a rotation about the origin, so need to subtract
    // rotation point off the point to be rotated.
    pointToRotate -= rotationPoint;

    // Perform the rotation.
    pointToRotate = RM & pointToRotate;

    // Return the rotated point to its new location relative to the rotation
    // point
    pointToRotate += rotationPoint;
}

void Foam::fv::propellerWakeProbe::genListProbeCells()
{
    Info<< postName_ << " write:" << nl;
    Info<< "    Find probe cells using distance = " << dist_ << " [m]" << endl << endl;

    for (int n = 0; n < RList_.size(); n++)
    {
        std::vector<label> temp;
        probeCells_.push_back(temp);

        std::vector<scalar> tempS;
        lAngle_.push_back(tempS);

        for (label iPt=0; iPt < listPoints_[n].size(); iPt++)
        {
            // Find cell containing probing point and its respective angle 
            label probeCell = mesh_.findCell(listPoints_[n][iPt]);
            if (probeCell != -1)
            {
                probeCells_[n].push_back(probeCell);
                lAngle_[n].push_back(angle_[n][iPt]);
            }
        }
    }

    // Just for debug
    /*
    for (int n = 0; n < RList_.size(); n++)
    {
        Pout<< "Processor " << Pstream::myProcNo() << ", annuli " << n << " has " << probeCells_[n].size() << " cells\n";
    }
    */
}

void Foam::fv::propellerWakeProbe::execute()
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

void Foam::fv::propellerWakeProbe::calculate()
{
    Info<< postName_ << " write:" << nl;
    Info<< "    Calculating wake fraction at probing points." << endl << endl;
    // Access field U to calculate wake fraction
    const volVectorField& U = mesh_.lookupObject<volVectorField>(UName_);

    for (int n = 0; n < RList_.size(); n++)
    {
        List<scalar> localAngle;
        List<scalar> wakeFactor;
        if (probeCells_[n].size()>0)
        {
            localAngle.resize(probeCells_[n].size(),0);
            wakeFactor.resize(probeCells_[n].size(),0);
            for (label iPt=0; iPt < probeCells_[n].size(); iPt++)
            {
                // a ratio of dot product of cell's velocity and propeller axis over ref (ship) velocity
                wakeFactor[iPt] = mag(U[probeCells_[n][iPt]] & coordSys_.e3())/mag(URef_);

                // Store respective angle
                localAngle[iPt] = lAngle_[n][iPt];
            }
        }

        // Gather data to master rank
        List<List<scalar>> gatheredWakeFrac(Pstream::nProcs());
        gatheredWakeFrac[Pstream::myProcNo()] = wakeFactor;
        Pstream::gatherList(gatheredWakeFrac);

        List<List<scalar>> gatheredAngle(Pstream::nProcs());
        gatheredAngle[Pstream::myProcNo()] = localAngle;
        Pstream::gatherList(gatheredAngle);

        if (Pstream::master())
        {
            // Append gathered data to final Final lists
            List<scalar> angleFinal;
            List<scalar> wakeFinal;
            for(label iProc=0; iProc<Pstream::nProcs(); iProc++)
            {
                for (label i=0; i<gatheredWakeFrac[iProc].size(); i++)
                {
                    wakeFinal.push_back(gatheredWakeFrac[iProc][i]);
                    angleFinal.push_back(gatheredAngle[iProc][i]);
                }
            }

            // Write data
            sortLists(angleFinal,wakeFinal);
            writeToFile(angleFinal,wakeFinal,n);
        }
    }
}

void Foam::fv::propellerWakeProbe::writeToFile(List<scalar>& angleList, List<scalar>& wakeList, label nAnnu) const
{
    // Write down data
    fileName outputDir = mesh_.time().constant()/"propellerPost/WakeProbe/wakeAtrR"+std::to_string(RList_[nAnnu])+".dat";

    autoPtr<OFstream> outputFilePtr;
    outputFilePtr.reset(new OFstream(outputDir));

    outputFilePtr()
        << "Wake fraction at r/R = " << RList_[nAnnu] << endl
        << "Time = " << mesh_.time().value() << " [s]" << endl
        << "Angle[degrees] WakeFraction" << endl;
    
    for (label iPt=0; iPt < wakeList.size(); iPt++)
    {
        outputFilePtr() << (angleList[iPt]*180/M_PI) << " " 
                        << wakeList[iPt]
                        << endl;
    }
}

void Foam::fv::propellerWakeProbe::makeFolder() const
{
    fileName outputDir = mesh_.time().constant()/"propellerPost/" + postName_;
    Foam::mkDir(outputDir);
}

bool Foam::fv::propellerWakeProbe::sortLists(List<scalar>& source, List<scalar>& target)
{
    // Check that A and B have the same size
    if (source.size() != target.size()) {
        return false;
    }

    // Pair the elements of source and target together
    std::vector<std::pair<double, double>> AB;
    for (size_t i = 0; i < source.size(); ++i) {
        AB.push_back(std::make_pair(source[i], target[i]));
    }

    // Sort the pairs based on the values from source
    std::sort(AB.begin(), AB.end());

    // Separate the sorted pairs back into source and target
    for (size_t i = 0; i < AB.size(); ++i) {
        source[i] = AB[i].first;
        target[i] = AB[i].second;
    }

    return true;
}
// ************************************************************************* //
