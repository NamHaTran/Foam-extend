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

#include "propellerControl.H"
#include "fvMesh.H"
#include "fvCFD.H"
#include "IFstream.H"
#include "syncTools.H"
#include "unitConversion.H"
#include <math.h>
// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::fv::propellerControl::propellerControl(const dictionary &dict, const fvMesh &mesh)
{
	bPropellerControl_ = dict.lookupOrDefault(
		"propellerControl",
		false);

	// Default initial values
	pimpleCounter_ = 0;

	sampleCounter_ = 0;

	averT_ = 0;

	averR_ = 0;

	averRPS_ = 0;

	bFirstRun_ = true;

	if (bPropellerControl_)
	{
		// For propeller control (rps)
		// rps_ = dict.get<scalar>("rpm") / 60;
		rps_ = readPropSpeed(dict, mesh)/60;

		// Read propellerControl subdict
		const dictionary &propControlDict(
			dict.subDict("propellerControlSettings"));

		// For propeller control
		propControlDict.lookup("relaxTime") >> relaxTime_;

		// active time for propeller control
		activeTime_ = propControlDict.lookupOrDefault(
			"activeTime",
			0.0);

		// Read sampleTime
		propControlDict.lookup("sampleTime") >> sampleTime_;

		// Set time counter to 0
		timeAccum_ = 0;

		// Get the patch name that is used for monitoring hull force
		propControlDict.lookup("hullPatchName") >> patchName_;

		// Get direction of resistance
		propControlDict.lookup("resistanceDir") >> resistanceDir_;

		// Normalize resistanceDir
		scalar resDirMag = mag(resistanceDir_);
		resistanceDir_.x() = resistanceDir_.x() / resDirMag;
		resistanceDir_.y() = resistanceDir_.y() / resDirMag;
		resistanceDir_.z() = resistanceDir_.z() / resDirMag;

		// Read nOuterCorrector from fvSolution
		dictionary fvSolutionDict;
		IOobject dictIO(
			"fvSolution",
			mesh.time().system(),
			mesh,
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

		getSFC(dict,mesh);

		// Output information
		Info << endl
			 << "    Propeller Speed Controller is activated with below settings:" << nl
			 << "    - Active time                      = " << activeTime_ << " [s]" << nl
			 << "    - Relax time                       = " << relaxTime_ << " [s]" << nl
			 << "    - Initial propeller speed          = " << rps_ * 60 << " [rpm]" << nl
			 << "    - Sample time                      = " << sampleTime_ << " [s]" << nl
			 << "    - Num of solver outer corrector    = " << nMaximumOuterCorrector_ << nl
			 << "    - Patch to get resistance          = " << patchName_ << nl
			 << "    - Resistance direction             = " << resistanceDir_ << endl;

		if (bSFC_)
		{
			Info << "    - Ship skin friction correction is activated" << nl
				 << "    - Skin friction correction         = " << SFC_ << " [N]" << endl;
		}
		else
		{
			Info << "    - Ship skin friction correction is deactivated" << endl;
		}
	}
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::fv::propellerControl::getSFC(const dictionary &dict, const fvMesh &mesh)
{
	// Read skin friction correction
	const dictionary &propControlDict(
			dict.subDict("propellerControlSettings"));

	bSFC_ = propControlDict.lookupOrDefault(
		"correctShipSkinFriction",
		false);

	// Input option
	if (bSFC_)
	{
		word calcOpt;
		propControlDict.lookup("inputSFCOption") >> calcOpt;
		if (calcOpt == "direct")
		{
			propControlDict.lookup("SFC") >> SFC_;
		}
		else if (calcOpt == "calculated")
		{
			const dictionary &calcSFCDict(
				propControlDict.subDict("calculateSFC"));

			// Form factor
			scalar K(0);
			scalar includeKCoef;
			bool bCalcK(false);
			bool bReadKFromFile(false);

			// Check if form factor is included
			bool bIncludeK;
			calcSFCDict.lookup("includeFormFactor") >> bIncludeK;

			if (bIncludeK)
			{
				includeKCoef = 1;

				word kOpt;
				calcSFCDict.lookup("inputK") >> kOpt;

				if (kOpt == "direct")
				{
					calcSFCDict.lookup("K") >> K;
				}
				else if (kOpt == "calculated")
				{
					bCalcK = true;

					// Read input mode of RFn01
					word RFn01Opt;
					calcSFCDict.lookup("inputRFn01") >> RFn01Opt;

					// 2 options:
					// 1. Read from dict directly
					if (RFn01Opt == "direct")
					{
						bReadKFromFile = false;
					}
					// 2. Read from file (in order to support Jupiter CFD development)
					else if (RFn01Opt == "fromFile")
					{
						bReadKFromFile = true;
					}
					else
					{
						FatalErrorIn("Foam::propellerControl::getSFC(const dictionary &dict, const fvMesh &mesh)") 
						<< bReadKFromFile << " is not an option of inputRFn01, available options are:" << nl
						<< "    direct      : input RFn01 directly\n"
						<< "    fromFile    : location of file containing RFn01\n"
						<< exit(FatalError);
					}
				}
				else
				{
					FatalErrorIn("Foam::propellerControl::getSFC(const dictionary &dict, const fvMesh &mesh)") 
					<< kOpt << " is not an option of inputK, available options are:" << nl
					<< "    direct      : input K directly\n"
					<< "    calculated  : calculate K from Resistance at Fn = 0.1\n"
					<< exit(FatalError);
				}
			}
			else
			{
				includeKCoef = 0;
			}

			// General information
			// Water phase name
			// "noothing" is just a default name
			word waterPhase;
			if (calcSFCDict.found("waterPhaseName"))
			{
				calcSFCDict.lookup("waterPhaseName") >> waterPhase;
			}
			else
			{
				waterPhase = "noothing";
			}

			// Ship velocity
			scalar Us;
			dict.lookup("URef") >> Us;

			// Water density
			scalar rho;
			dict.lookup("rhoRef") >> rho;
			
			// Wet area of scaled ship
			scalar scaledSWet;
			calcSFCDict.lookup("scaledSWet") >> scaledSWet;

			// Ship scale ratio
			scalar scaleRatio;
			calcSFCDict.lookup("scaleRatio") >> scaleRatio;
			
			// Cf correction
			scalar cfCorr;
			calcSFCDict.lookup("CfCorrection") >> cfCorr;

			// Ship scale ratio
			scalar Lwl;
			calcSFCDict.lookup("Lwl") >> Lwl;

			// Fluid viscosity nu
			dictionary transProperties;
			IOobject dictIO(
				"transportProperties",
				mesh.time().constant(),
				mesh,
				IOobject::MUST_READ);
			transProperties = IOdictionary(dictIO);

			dimensionedScalar nuDim;
			scalar nu;
			if (waterPhase == "noothing") // No waterPhase name is declared
			{
				// Read nu from transportProperties
				transProperties.lookup("nu") >> nuDim;
			}
			else
			{
				const dictionary &transProperties_water(
					transProperties.subDict(waterPhase));
				// Read nu from subdict
				transProperties_water.lookup("nu") >> nuDim;
			}

			nu = nuDim.value();

			// Reynolds
			scalar ReS(Us*Lwl/nu); //Re of scale ship
			scalar Uf(Us*pow(scaleRatio,0.5));
			scalar ReF(Uf*Lwl*scaleRatio/nu); //Re of full ship

			// Read CF equation
			word CFEqn;
			calcSFCDict.lookup("CFEqn") >> CFEqn;

			// Calculate CF
			scalar CfS = calcCf(ReS, CFEqn);
			scalar CfF = calcCf(ReF, CFEqn);

			// Calculate Form factor if required
			if (bCalcK)
			{
				scalar RFn01;

				if (!bReadKFromFile)
				{
					calcSFCDict.lookup("RFn01") >> RFn01;
				}
				else
				{
					// Read RFn01 from file
					fileName  RFn01FileName;
					calcSFCDict.lookup("RFn01FileName") >> RFn01FileName;

					RFn01 = readNumberFromFile(RFn01FileName,mesh);
				}
				

				// U and Re at Fn = 0.1
				scalar UFn01 = 0.1*pow(9.81*Lwl,0.5);
				scalar ReFn01 = UFn01*Lwl/nu;

				// Calc Cf
				scalar CfFn01 = calcCf(ReFn01, CFEqn);

				// Calc Ct
				scalar CtFn01 = RFn01/(0.5*rho*UFn01*UFn01*scaledSWet);

				// Calc Form factor
				K = CtFn01/CfFn01 - 1;

				// Info << "Form factor = " << K << "\n";
			}

			SFC_ = 0.5*rho*scaledSWet*Us*Us*((1+includeKCoef*K)*(CfS - CfF) - cfCorr);
		}
		else
		{
			FatalErrorIn("Foam::propellerControl::getSFC(const dictionary &dict, const fvMesh &mesh)") 
			<< calcOpt << " is not an option of inputSFCOption, available options are:" << nl
			<< "    direct      : input SFC directly\n"
			<< "    calculated  : calculate SFC from form factor\n"
			<< exit(FatalError);
		}
	}
	else
	{
		SFC_ = 0;
	}
}

Foam::scalar Foam::fv::propellerControl::KarmanSchoeherr(Foam::scalar Rn) const
{
	//Function solves Karman-Schoenherr equation
	scalar CFInit(0.001);
	scalar error(1);

	while (error > 1e-6)
	{
		scalar f = 0.242*pow(CFInit,-0.5)-log10(Rn*CFInit);
		scalar divf = -0.5*0242*pow(CFInit,-1.5)-Rn/(log(10.0)*Rn*CFInit);
		scalar CF = CFInit-f/divf;
		error=mag((CF-CFInit)/CFInit);
		CFInit=CF;
	}
	
	return CFInit;
}

Foam::scalar Foam::fv::propellerControl::calcCf(Foam::scalar Rn, word CFEqn) const
{
	if (CFEqn == "powerLaw")
	{
		return (0.0576*pow(Rn,-1/5));
	}
	else if (CFEqn == "calibPowerLaw")
	{
		return (0.0592*pow(Rn,-1/5));
	}
	else if (CFEqn == "Schlichting")
	{
		return (pow(2*log10(Rn)-0.65,-2.3));
	}
	else if (CFEqn == "ITTC1957")
	{
		return (0.075/pow(log10(Rn) - 2,2));
	}
	else if (CFEqn == "KarmanSchoenherr")
	{
		return (KarmanSchoeherr(Rn));
	}
	else
	{
		FatalErrorIn("Foam::propellerControl::calcCf(Foam::scalar Rn, word CFEqn)") 
		<< CFEqn << " is not an option of CFEqn, available options are:" << nl
		<< "    powerLaw           : Cf = 0.0576Re^(-1/5) for 5e5 < Re < 1e7" << endl
		<< "    calibPowerLaw      : Cf = 0.0592Re^(-1.5) for 5e5 < Re < 1e7" << endl
		<< "    Schlichting        : Cf = (2log10(Re) - 0.65)^(-2.3) for Re < 1e9" << endl
		<< "    ITTC1957           : Cf = 0.075/(log10(Re) - 2)^2" << endl
		<< "    KarmanSchoenherr   : log10(Re*Cf) = 0.242*Cf^(-1/2)" << endl
		<< exit(FatalError);
	}
}

label Foam::fv::propellerControl::getCounter() const
{
	return pimpleCounter_;
}

void Foam::fv::propellerControl::setCounter(label i)
{
	pimpleCounter_ = i;
}

bool Foam::fv::propellerControl::active() const
{
	return bPropellerControl_;
}

Foam::scalar Foam::fv::propellerControl::calculateBeta(
	const scalar thrust,
	const scalar rps) const
{
	//return fabs(thrust) / pow(rps, 2);

	//Use TMin to avoid negative thrust
	return max(TMin_,mag(thrust))/pow(rps, 2);
}

Foam::scalar Foam::fv::propellerControl::calculateDnDT(
	const scalar thrust,
	const scalar res,
	const scalar beta,
	const scalar rps_prev,
	const scalar relaxTime) const
{
	return (mag(res) - mag(thrust)) / (2 * beta * rps_prev * relaxTime);
}
Foam::scalar Foam::fv::propellerControl::averageValue(
	const std::vector<scalar> &vector) const
{
	scalar sum_ave = 0;
	forAll(vector, i)
	{
		sum_ave += vector[i];
	}
	return sum_ave / vector.size();
}
Foam::scalar Foam::fv::propellerControl::propellerControlLoop(
	scalar thrust,
	const scalar dt,
	const fvMesh &mesh,
	const scalar currentOmega)
{
	bool finalPimpleLoop(false);

	/* In case correctShipSkinFriction is true, the thrust used
	to calib propeller speed must be bigger than real thrust a value of SFC because:
	LF = (Rtow - (Rslf - Thrust))/(Rtow - SFC)
	The desired LF is 1 (force balance), then
	Thrust = Rslf - SFC
	*/
	thrust = thrust + SFC_;

	scalar rpsFinal = radsToRpm(currentOmega) / 60;

	// Check first run to avoid wrong resistance value.
	/* At the first run, force pointer may not be available
	so the controller will not work at the first run (both 
	running from time 0 or latest time)
	*/

	if (mesh.time().value() > activeTime_ && !bFirstRun_)
	{
		scalar rHull(0);

		//At each time step, get Resistance and Thrust at the last pimpleCounter_
		if (pimpleCounter_ >= nMaximumOuterCorrector_-1)
		{
			// Get ship resistance
			auto *ptr = mesh.getObjectPtr<volVectorField>(("force")); // - Get the force pointer at specified patch name
			if (ptr)
			{
				auto Resistance = sum(ptr->boundaryFieldRef()[mesh.boundaryMesh().findPatchID(patchName_)]);
				reduce(Resistance, sumOp<vector>());

				// Dot product of Resistance and resistanceDirs vector
				rHull = Resistance.x() * resistanceDir_.x() + Resistance.y() * resistanceDir_.y() + Resistance.z() * resistanceDir_.z();

				averR_ += rHull;
				timeAccum_ += dt;
				currR_ = rHull;

				// Output info
				Info << "Propeller Control output:" << endl
					<< "    Hull resistance  = " << mag(currR_) << endl
					<< "    Rotor net thrust = " << mag(thrust - SFC_) << endl
					<< "    Accumulated Time = " << timeAccum_ << endl;

				// Store propeller thrust
				averT_ += thrust;
				currT_ = thrust;
			}
			else
			{
				FatalErrorInFunction
                        << "Cannot find any force monitor\n" << abort(FatalError);
			}

			finalPimpleLoop=true;

			pimpleCounter_ = 0;
		}
		else
		{
			pimpleCounter_++;
		}

		//Check sampling time condition
		if ((timeAccum_ < sampleTime_) && finalPimpleLoop)
		{
			//Calculate rotation speed (ni) of each time step

			/*If sampleCounter_ == 0, the current speed of propeller
			is taken as an initia value, otherwise, the newly calculated
			speed (ni) is used to calculate new speed.
			When timeAccum_ < sampleTime_, the new speeds are not
			outputted to propellerDisk model, they are stored in currRPS_
			instead
			*/
			if (sampleCounter_ == 0)
			{
				Info << "    Initial propeller speed           = " << rpsFinal*60 << " [rpm]" << endl;
				currRPS_ = rpsFinal;
			}

			const scalar betai = calculateBeta(currT_, currRPS_);
			const scalar ni = currRPS_ + calculateDnDT(currT_, currR_, betai, currRPS_, relaxTime_) * dt;
			Info << "    Current temporary propeller speed = " << ni*60 << " [rpm]" << endl;
			
			averRPS_ += ni;
			currRPS_ = ni;

			//Increase counter
			sampleCounter_++;

			writePropSpeed(mesh, currRPS_*60);
		}
		//At the last pimpeCounter, if sampleTime condition is reached, calculate new Omega
		else if ((timeAccum_ >= sampleTime_) && finalPimpleLoop)
		{
			const scalar tMin = 1;
			averT_ = averT_/(sampleCounter_+1); //Add 1 to counter for the last time step
			averR_ = averR_/(sampleCounter_+1);
			averRPS_ = averRPS_/(sampleCounter_); //Note, don't add 1

			const scalar betaAver = max(tMin, averT_) / pow(averRPS_, 2);
			rpsFinal = currRPS_ + calculateDnDT(averT_, averR_, betaAver, averRPS_, relaxTime_) * dt;

			Info << "Propeller Control output at blade passing period:" << endl
					<< "    Average Thrust            = " << mag(averT_) - SFC_ << endl
					<< "    Average Hull Resistance   = " << mag(averR_) << endl
					<< "    Average propeller speed   = " << averRPS_*60 << " [rpm]"  << endl
					<< "    New propeller speed       = " << rpsFinal*60 << " [rpm]"  << endl;
			
			//Reset sampleCounter_
			sampleCounter_ = 0;

			//Reset timeAccum_
			timeAccum_ = 0;

			//Reset averaged variables
			averT_ = 0;
			averR_ = 0;
			averRPS_ = 0;

			writePropSpeed(mesh, rpsFinal*60);
		}

		// Disable first run check
		if ((pimpleCounter_>= nMaximumOuterCorrector_-1) && bFirstRun_)
		{
			bFirstRun_ = false;
		}
	}
	else
	{
		// Count pimple iteration
		if (pimpleCounter_ >= nMaximumOuterCorrector_-1)
		{
			pimpleCounter_ = 0;
		}
		else
		{
			pimpleCounter_++;
		}
		// Disable first run check
		if ((pimpleCounter_>= nMaximumOuterCorrector_-1) && bFirstRun_)
		{
			bFirstRun_ = false;
		}
	}

	return rpmToRads(rpsFinal * 60);
}

void Foam::fv::propellerControl::writePropSpeed(const fvMesh &mesh, const scalar rpm) const
{
	//Info << mesh.time().rootPath() + "/" + mesh.time().globalCaseName() + "/constant" << endl;
	IOdictionary resultDict
	(
		IOobject
		(
			"propellerControlResults",
			mesh.time().constant(),
			mesh,
			IOobject::NO_READ,
			IOobject::NO_WRITE //AUTO_WRITE
		)
	);
	resultDict.set("rpm", rpm);
	resultDict.Foam::regIOobject::write();

	//fileName outputDir = mesh.time().rootPath()/mesh.time().globalCaseName()/"constant" ;

	// File pointer to direct the output to
	//autoPtr<OFstream> outputFilePtr;
    // Open the file in the newly created directory
    //outputFilePtr.reset(new OFstream(outputDir/"propellerControlResults"));	

	// Write
	//outputFilePtr() << "//**********************************************//" << endl;
	//outputFilePtr() << "FoamFile" << nl
	//				<< "{" << nl
	//				<< "    version     2.0;" << nl
	//				<< "    format      ascii;" << nl
	//				<< "    class       dictionary;" << nl
	//				<< "    location    \"constant\";" << nl
	//				<< "    object      propellerControlResults;" << nl
	//				<< "}" << endl;
	//outputFilePtr() << "//**********************************************//" << endl << endl;

	//outputFilePtr() << "rpm " << rpm << ";" << endl;
}

Foam::scalar Foam::fv::propellerControl::readPropSpeed
(
	const dictionary &fvOptionsDict,
	const fvMesh &mesh
) const
{
	scalar rpm;

	// Read from propellerControlResults if it is presented, else read from fvOptions as usual
	dictionary propResultsDict;
	IOobject dictIO
	(
		"propellerControlResults",
		mesh.time().constant(),
		mesh,
		IOobject::READ_IF_PRESENT
	);

	if (!dictIO.typeHeaderOk<dictionary>(true))
	{
		rpm = fvOptionsDict.get<scalar>("rpm");
	}
	else
	{
		propResultsDict = IOdictionary(dictIO);
		rpm = propResultsDict.get<scalar>("rpm");
	}

	return rpm;
}

Foam::vector Foam::fv::propellerControl::getResistanceDir() const
{
	return resistanceDir_;
}

Foam::scalar Foam::fv::propellerControl::readNumberFromFile(const std::string& fileName, const fvMesh &mesh)
{
    std::ifstream inputFile(mesh.time().constant()/fileName);

    if (inputFile.is_open())
    {
        scalar number;
        inputFile >> number;
        inputFile.close();

        return number;
    }
    else
    {
        FatalErrorInFunction << "Failed to open the file " << fileName 
		<< " at " << mesh.time().constant() 
		<< Foam::exit(Foam::FatalError);
    }
}
// ************************************************************************* //
