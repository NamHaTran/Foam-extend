const dictionary& pimpleDict = mesh.solutionDict().subDict("PIMPLE");

int nNonOrthCorr =
    pimpleDict.getOrDefault<int>("nNonOrthogonalCorrectors", 0);
