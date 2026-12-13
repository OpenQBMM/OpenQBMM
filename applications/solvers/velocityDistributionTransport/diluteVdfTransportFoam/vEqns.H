for (label nodei = 0; nodei < phase2->nNodes(); nodei++)
{
    const volVectorField& Ui = phase2->U(nodei);

    // Per unit volume of the particles of the node, as its sources
    fvVectorMatrix UEqn
    (
        rho2*fvm::ddt(Ui)
      - rho2*fvc::ddt(Ui)
     ==
        AEqns[nodei]
    );

    UEqn.relax();
    UEqn.solve();
}

phase2->correct();
