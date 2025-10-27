forAll(fluidRegions, i)
{
    twoPhaseMixtureThermo& mixture = mixtureFluid[i];
    //radiation::radiationModel& rad = radiation[i]; //check whether this solver support radiation, fvOptions
    //fv::options& fvOptions = fluidFvOptions[i];
    //volScalarField& he = thermo.he();
    //fvOptions.correct(he);
    mixture.correct();
    //rad.correct();
}

forAll(solidRegions, i)
{
    solidThermo& thermo = thermos[i];
    fv::options& fvOptions = solidHeatSources[i];
    volScalarField& h = thermo.he();
    fvOptions.correct(h);
    thermo.correct();
}

