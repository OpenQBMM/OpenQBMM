// Transport of the solute and of the impurities, whose exchange with the
// crystals follows in the population balance. It is solved once in a step, and
// not relaxed: a relaxed equation does not conserve the species
forAll(species, i)
{
    volScalarField& C = species[i];

    const volScalarField DEff
    (
        IOobject::groupName("DEff", C.name()),
        turbulence->nut()/Sct + diffusivities[i]
    );

    fvScalarMatrix CEqn
    (
        fvm::ddt(C)
      + fvm::div(phi, C)
      - fvm::laplacian(DEff, C)
     ==
        fvOptions(C)
    );

    fvOptions.constrain(CEqn);
    CEqn.solve();
    fvOptions.correct(C);

    Info<< C.name() << " min/max = " << gMin(C) << ", " << gMax(C) << endl;
}
