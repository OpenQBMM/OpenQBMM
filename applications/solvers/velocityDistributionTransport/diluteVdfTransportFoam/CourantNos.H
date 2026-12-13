scalar CoNum = 0.5*gMax
(
    fvc::surfaceSum
    (
        mag(phi1)
    )().primitiveField()/mesh.V().field()
)*runTime.deltaTValue();

// Compute Courant number based on node velocities
CoNum = max(CoNum, phase2->CoNum());

// The transport of the moments stays realizable for a time step up to a
// factor times the present one, which its scheme returns
// (realizableDeltaTFactor). setDeltaT scales the step by maxCo/(CoNum + SMALL),
// bounded by 1 + 0.1 times that ratio and by 1.2: maxCo is lowered so that
// the scaling does not exceed 0.95 times the realizable factor. The margin of
// 5 % covers the change of the fluxes over the step and the adjustment of the
// step to a write time.
{
    const scalar realizableFactor = 0.95*phase2->realizableDeltaTFactor();
    const scalar maxCoFactor = maxCo/(CoNum + SMALL);
    const scalar freeFactor =
        min(min(maxCoFactor, 1 + 0.1*maxCoFactor), scalar(1.2));

    if (realizableFactor < freeFactor)
    {
        Info<< "The step limited to " << realizableFactor
            << " times the last by the realizability of the transport of "
            << "the moments" << endl;

        maxCo = realizableFactor*(CoNum + SMALL);
    }
}

Info<< "Max Courant Number = " << CoNum << endl;
