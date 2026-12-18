{
    volScalarField::Internal Su
    (
        IOobject("Su_crys", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimMass/dimVolume/dimTime, 0.0)
    );

    if (populationBalance->speciesCoupled())
    {
        const volScalarField::Internal& SYact = populationBalance->SYact();

        forAll(Su, celli)
        {
            // SYact is the exact solid-phase gain inferred from the discrete
            // third-moment increment over this Euler time step.
            Su[celli] = -SYact[celli];
        }
    }

    volScalarField speciesDiffusivity
    (
        IOobject
        (
            "speciesDiffusivity",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        turbulence->nut()/Sct + molarDiff
    );
    speciesDiffusivity.correctBoundaryConditions();

    // Force first-order Euler for dissolved species so that solid-to-liquid
    // mass transfer matches the discrete moment increment exactly.
    fv::EulerDdtScheme<scalar> speciesDdt(mesh);

    fvScalarMatrix CEqn
    (
        speciesDdt.fvmDdt(C)
      + fvm::div(phi, C)
      - fvm::laplacian(speciesDiffusivity, C)
     ==
        Su
      + fvOptions(C)
    );

    fvOptions.constrain(CEqn);
    CEqn.solve();
    fvOptions.correct(C);
    C.correctBoundaryConditions();

    forAll(C.primitiveField(), celli)
    {
        const scalar value = C[celli];
        const scalar localScale = max(mag(value), scalar(1));

        if (!std::isfinite(value) || value < -ROOTSMALL*localScale)
        {
            FatalErrorInFunction
                << "The coupled solute update produced invalid C=" << value
                << " in cell " << celli << ". Reduce deltaT or use a more "
                << "bounded transport discretization."
                << exit(FatalError);
        }
    }

    dimensionedScalar minC("minC", dimDensity, 0.0);
    dimensionedScalar maxC("maxC", dimDensity, GREAT);
    C.clamp_range(minC, maxC);
    C.correctBoundaryConditions();

    if (saturationModel)
    {
        Csat = saturationModel->Csat(T);
        Csat.correctBoundaryConditions();

        sigma =
            (C - Csat)
           /max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL));
        sigma.correctBoundaryConditions();
    }

    Info<< "C equation solved. Min/max C = " << gMin(C) << " / " << gMax(C)
        << endl;
}
