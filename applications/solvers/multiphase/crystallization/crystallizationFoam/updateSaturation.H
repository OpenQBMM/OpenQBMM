{
    // Keep supersaturation and laminar/turbulent viscosity synchronized with
    // the current temperature and flow state before evaluating crystal PBE
    // source terms.
    if (saturationModel)
    {
        Csat = saturationModel->Csat(T);
        Csat.correctBoundaryConditions();

        sigma =
            (C - Csat)
           /max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL));
        sigma.correctBoundaryConditions();
    }

    nu = turbulence->nu();
    nu.correctBoundaryConditions();
}
