// from compressibleInterFoam (unchanged)
{
    fvScalarMatrix TEqn
    (
        fvm::ddt(rho, T) + fvm::div(rhoPhi, T) - fvm::Sp(contErr, T)
      - fvm::laplacian(turbulence.alphaEff(), T)
      + (
             divUp - contErr/rho*p
          +  (fvc::ddt(rho, K) + fvc::div(rhoPhi, K))() - contErr*K
        )
       *(
           alpha1()/mixture.thermo1().Cv()()
         + alpha2()/mixture.thermo2().Cv()()
        )
     ==
        fvOptions(rho, T)
    );

    TEqn.relax();

    fvOptions.constrain(TEqn);

    if (coupled)
    {
        fvMatrixAssemblyPtr->addFvMatrix(TEqn);
    }
    else
    {
        TEqn.solve();

        fvOptions.correct(T);
	
        Info << "Limiting T to [" << TMinRaw << ", " << TMaxRaw << "]" << endl;
        T = Foam::max(T, TMinDim);
        T = Foam::min(T, TMaxDim);


        mixture.correctThermo();
        mixture.correct();
    }
}
