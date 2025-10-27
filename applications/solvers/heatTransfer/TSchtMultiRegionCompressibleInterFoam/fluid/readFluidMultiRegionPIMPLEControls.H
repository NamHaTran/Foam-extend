/*
const dictionary& pimpleDict = mesh.solutionDict().subDict("PIMPLE");

const int nCorr =
    pimpleDict.lookupOrDefault<int>("nCorrectors", 1);

const int nOuterCorr =
    pimpleDict.lookupOrDefault<int>("nOuterCorrectors", 1);

const int nNonOrthCorr =
    pimpleDict.lookupOrDefault<int>("nNonOrthogonalCorrectors", 0);

const bool momentumPredictor =
    pimpleDict.lookupOrDefault("momentumPredictor", true);



// needed?
int nEnergyCorrectors = 
    pimpleDict.lookupOrDefault<int>("nEnergyCorrectors", 1);

const bool turbOnFinalIterOnly = 
    pimpleDict.lookupOrDefault<Switch>("turbOnFinalIterOnly", true);

const bool transonic = 
    mesh.solutionDict().lookupOrDefault<Switch>("transonic", false);
*/

Foam::pimpleControl pimple(mesh);

// read T limitations
	const dictionary& TDict = mesh.solutionDict().subDict("TLimits");
	scalar TMinRaw = TDict.lookupOrDefault<scalar>("TMin", 0.1);
	scalar TMaxRaw = TDict.lookupOrDefault<scalar>("TMax", GREAT);
	const dimensionedScalar TMinDim("TMin", T.dimensions(), TMinRaw);
	const dimensionedScalar TMaxDim("TMax", T.dimensions(), TMaxRaw);
 