if (impurities.size())
{
    volScalarField speciesDiffusivity
    (
        IOobject
        (
            "speciesDiffusivity.impurity",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        turbulence->nut()/Sct + molarDiff
    );
    speciesDiffusivity.correctBoundaryConditions();

    fv::EulerDdtScheme<scalar> speciesDdt(mesh);

    forAll(impurities, i)
    {
        volScalarField& impurity = impurities[i];

        volScalarField::Internal source
        (
            IOobject
            (
                "Su_" + impurity.name(),
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh,
            dimensionedScalar(dimMass/dimVolume/dimTime, 0.0)
        );

        if (populationBalance->speciesCoupled())
        {
            const volScalarField::Internal& solidGain =
                populationBalance->SIact(i);

            forAll(source, celli)
            {
                source[celli] = -solidGain[celli];
            }
        }

        fvScalarMatrix impurityEqn
        (
            speciesDdt.fvmDdt(impurity)
          + fvm::div(phi, impurity)
          - fvm::laplacian(speciesDiffusivity, impurity)
         ==
            source
          + fvOptions(impurity)
        );

        fvOptions.constrain(impurityEqn);
        impurityEqn.solve();
        fvOptions.correct(impurity);
        impurity.correctBoundaryConditions();

        forAll(impurity.primitiveField(), celli)
        {
            const scalar value = impurity[celli];
            const scalar localScale = max(mag(value), scalar(1));

            if (!std::isfinite(value) || value < -ROOTSMALL*localScale)
            {
                FatalErrorInFunction
                    << "The coupled impurity update produced invalid "
                    << impurity.name() << '=' << value << " in cell "
                    << celli << ". Reduce deltaT or use a more bounded "
                    << "transport discretization."
                    << exit(FatalError);
            }
        }

        dimensionedScalar minCi("minCi", dimDensity, 0.0);
        dimensionedScalar maxCi("maxCi", dimDensity, GREAT);
        impurity.clamp_range(minCi, maxCi);
        impurity.correctBoundaryConditions();

        Info<< impurity.name() << " equation solved. Min/max "
            << impurity.name() << " = " << gMin(impurity) << " / "
            << gMax(impurity) << endl;
    }
}
