// The Courant number the step is set on (setDeltaT.H)
scalar CoNum = 0;

{
    // The flux of the velocity of the liquid, which its mass is
    // transported on
    const scalarField sumPhi
    (
        fvc::surfaceSum(mag(liquid.phi()))().primitiveField()
    );

    const scalar liquidCoNum =
        0.5*gMax(sumPhi/mesh.V().field())*runTime.deltaTValue();

    Info<< "Courant Number of the liquid max: " << liquidCoNum << endl;

    // What the fluxes that carried the volume fractions in the last step
    // take from a cell in a step, per unit of what it holds
    // (bubbleSystem::correctOutflowRate): the bound of the explicit
    // transport of the moments of every node and of the mass of the
    // liquid, which the flux of the velocity of the liquid does not give
    // on the faces where its two streams differ
    scalar fractionsCoNum =
        gMax(fluid.outflowRate().primitiveField())*runTime.deltaTValue();

    if (fluid.outflowRateSet())
    {
        // The largest outflow rate of the last step times its step, the
        // Courant number of the explicit transport of the fractions
        Info<< "Courant Number of the fractions max: " << fractionsCoNum
            << endl;
    }
    else
    {
        fractionsCoNum = bubbles.velocityCoNum();

        // Before the first transport of a fresh start, where the outflow
        // rate measures nothing yet: the largest Courant number of the
        // velocities the nodes start with (dispersedPhase::velocityCoNum)
        Info<< "Courant Number of the node velocities max: "
            << fractionsCoNum << endl;
    }

    CoNum = max(liquidCoNum, fractionsCoNum);

    // The transport of the bubbles is realizable up to a factor on the step
    // (bubbleSystem::realizableDeltaTFactor), which bounds the step whatever
    // the Courant number: maxCo is lowered so that setDeltaT scales the step
    // by that factor at most. The 5 % margin covers the change of the
    // fluxes and the rounding of a step to a write time.
    const scalar realizableFactor = 0.95*fluid.realizableDeltaTFactor();

    // The factor setDeltaT would apply without the bound, its growth
    // limited as setDeltaT limits it
    const scalar maxCoFactor = maxCo/(CoNum + SMALL);
    const scalar freeFactor =
        min(min(maxCoFactor, 1 + 0.1*maxCoFactor), scalar(1.2));

    if (realizableFactor < freeFactor)
    {
        // The factor on the last step up to which the transport of the
        // bubbles is realizable, with its margin, where it is below the one
        // setDeltaT would apply: the step is scaled by it
        Info<< "deltaT factor: realizable transport = " << realizableFactor
            << endl;

        maxCo = realizableFactor*(CoNum + SMALL);
    }

    // The bubble pressure is explicit on the faces of every outer
    // corrector: the step is bounded by maxCoBubblePressure (0.3) on the
    // Courant number of the speed of sound of the bubble phase, sqrt(G' S),
    // unless the holdup is solved implicitly (implicitBubblePressure).
    const scalar bubblePressureCoNum = fluid.bubblePressureCoNum();

    if (bubblePressureCoNum > 0 && fluid.implicitBubblePressure())
    {
        // The largest Courant number on the speed of sound of the bubble
        // phase, reported only: the holdup is implicit
        Info<< "Courant Number of the bubble pressure max: "
            << bubblePressureCoNum << endl;
    }
    else if (bubblePressureCoNum > 0)
    {
        const scalar maxCoBubblePressure =
            runTime.controlDict().getOrDefault<scalar>
            (
                "maxCoBubblePressure",
                0.3
            );

        // The largest Courant number on the speed of sound of the bubble
        // phase, which maxCoBubblePressure bounds
        Info<< "Courant Number of the bubble pressure max: "
            << bubblePressureCoNum << endl;

        const scalar bubblePressureFactor =
            maxCoBubblePressure/bubblePressureCoNum;

        if (bubblePressureFactor*(CoNum + SMALL) < maxCo)
        {
            if (bubblePressureFactor < freeFactor)
            {
                // The factor on the last step that brings the Courant
                // number of the bubble pressure to maxCoBubblePressure,
                // where it is below the one setDeltaT would apply
                Info<< "deltaT factor: bubble pressure = "
                    << bubblePressureFactor << endl;
            }

            maxCo = bubblePressureFactor*(CoNum + SMALL);
        }
    }
}
