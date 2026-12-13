PtrList<fvVectorMatrix> AEqns(phase2->nNodes());

volScalarField Kd
(
    IOobject
    (
        "Kd",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimDensity/dimTime, 0.0)
);

volVectorField dragSource
(
    IOobject
    (
        "dragSource",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimAcceleration*dimDensity, Zero)
);

volVectorField F
(
    IOobject
    (
        "F",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimAcceleration*dimDensity, Zero)
);

{
    // Force of the fluid's effective stress per unit volume of fluid,
    // div(alpha1 tau1)/alpha1; devRhoReff is -alpha1 tau1
    const volVectorField divTau1
    (
       -fvc::div(phase1->turbulence().devRhoReff())
       /max(alpha1, phase1->residualAlpha())
    );

    // The equation of a node is written per unit volume of the particles
    // it carries: its velocity relaxes to that of the fluid at the rate
    // Ki/rho2, and where the node carries nothing it is the velocity of a
    // single particle in the fluid.
    // The fluid receives the forces of the nodes weighted by their volume
    // fractions, nil where they carry none.
    forAll(AEqns, nodei)
    {
        const volScalarField alpha(phase2->volumeFraction(nodei));

        const volVectorField& Ui = phase2->U(nodei);

        AEqns.set
        (
            nodei,
            new fvVectorMatrix(Ui, Ui.dimensions()*dimDensity*dimVol/dimTime)
        );

        // Drag coefficient per unit volume of the particles of the node
        const volScalarField Kdi(drag->Ki(nodei, 0));

        dragSource += alpha*Kdi*Ui;
        Kd += alpha*Kdi;

        // Pressure gradient, gravity, the fluid's stress and the drag
        AEqns[nodei] +=
            (
              - fvc::grad(p)
              + rho2*g
              + divTau1
            )
          + Kdi*U1 - fvm::Sp(Kdi, Ui);

        // Lift, wall lubrication and turbulent dispersion: on the fluid
        // weighted by the volume fraction of the node, on the node per unit
        // volume of its particles
        if (lift.valid())
        {
            F += lift->F(nodei, 0);
            AEqns[nodei] -= lift->Fi(nodei, 0);
        }
        if (wallLubrication.valid())
        {
            F += wallLubrication->F(nodei, 0);
            AEqns[nodei] -= wallLubrication->Fi(nodei, 0);
        }
        if (turbulentDispersion.valid())
        {
            // D grad(alpha)/alpha, the gradient of the logarithm of the
            // fraction, taken on the fraction bounded below by the residual
            // fraction, where the node carries nothing
            const volVectorField Fi(turbulentDispersion->F(nodei, 0));

            F += Fi;
            AEqns[nodei] -= Fi/max(alpha, phase2->residualAlpha());
        }
    }
}
