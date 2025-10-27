// from compressibleInterFoam (unchanged)


if (finalIter)
{
    mesh.data().setFinalIteration(true);
}


if (frozenFlow)
{   
    // from compressibleAlphaEqnSubCycle
    #include "contErr.H"
    volScalarField divUp("divUp", fvc::div(fvc::absolute(phi, U), p));
    #include "TEqn.H"
}
else
{
    //while (pimple.loop()) //for (int oCorr=0; oCorr<nOuterCorr; ++oCorr)
    //{
        #include "alphaControls.H" // which version should be used -> gerneal icAlpha!
        #include "compressibleAlphaEqnSubCycle.H"

        mixture.correct();

        turbulence.correctPhasePhi();

        #include "UEqn_custom.H"
        volScalarField divUp("divUp", fvc::div(fvc::absolute(phi, U), p));
        #include "TEqn_custom.H" // EEqn would be needed to include radiation
                        // T sufficient if no rad?

        if (!coupled)
        {
            Info<< "\nSolving for fluid region " << fluidRegions[i].name() << endl;
            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                turbulence.correct();
            }
        }
    //}
}

if (finalIter)
{
    mesh.data().setFinalIteration(false);
}
