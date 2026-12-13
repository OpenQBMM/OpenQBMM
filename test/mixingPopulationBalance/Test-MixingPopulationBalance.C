/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    Test-MixingPopulationBalance

Description
    Checks the population balance of two environments of a mixture
    fraction, mixingPbe, in one cell of homogeneous turbulence, on a
    population whose evolution is known in closed form.

    The cell holds two streams, 0.7 of its fluid at a mixture fraction of
    zero and 0.3 at one, mixed by the interaction by exchange with the mean
    (IEM). The stream at one carries a population of moments mu_k, the
    other none, and nothing acts on the population but mixing. The
    population of an environment is then mu_k times its mixture fraction
    at every time, since both are mixed in the same way, which gives the
    two moment sets the model transports:

    \f[
        \langle m_k \rangle = \mu_k \langle \xi \rangle, \qquad
        \langle \xi m_k \rangle = \mu_k \langle \xi^2 \rangle,
    \f]

    the first constant and the second following the second moment of the
    mixture fraction, whose variance decays as exp(-Cphi epsilon/k t). The
    checks, at every step:

    - \<xi^2\> follows its exact value to a relative 1e-8;
    - \<m_k\> stays constant to a relative 1e-10, round-off;
    - \<xi m_k\> follows mu_k \<xi^2\> to a relative 2e-3, the first-order
      error in the time step of the implicit Euler scheme it is solved
      with. A model that does not tell the environments apart sets
      \<xi m_k\> to \<xi\>\<m_k\>, mu_k \<xi\>^2, at the first step; a source of
      \<xi m_k\> that mixes at another rate than the mixture fraction
      drifts from mu_k \<xi^2\> over the run.

    In caseNucleation the weights are volume fractions and the size a
    length, and particles of size x_0 form at the constant rate J in both
    environments. A nucleus adds its share c x_0^(k + q) to the moment of
    order k, its volume pi x_0^3/6 times x_0^k (quadratureNode), so that
    the population of each environment gains S_k = J c x_0^(k + q) per unit
    time. Mixing leaves \<m_k\> and \<xi\> unchanged and relaxes
    \<xi m_k\> - \<xi\>\<m_k\> at Cphi epsilon/k, which the nuclei, born in
    both environments alike, leave as it is, so that

    \f[
        \langle m_k \rangle = \mu_k \langle \xi \rangle + S_k t, \qquad
        \langle \xi m_k \rangle =
            \mu_k \langle \xi^2 \rangle + \langle \xi \rangle S_k t,
    \f]

    checked to the same tolerances. Without nucleation S_k is zero.

    Run from the directory of the case.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "psiThermo.H"
#include "turbulentFluidThermoModel.H"
#include "hexCellFvMesh.H"
#include "populationBalanceModel.H"

using namespace Foam;


int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "setRootCase.H"
    #include "createTime.H"

    Foam::simplifiedMeshes::hexCellFvMesh mesh(runTime);

    autoPtr<psiThermo> pThermo(psiThermo::New(mesh));
    psiThermo& thermo = pThermo();

    volScalarField rho
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        thermo.rho()
    );

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimVelocity, Zero),
        thermo.p().boundaryField().types()
    );

    #include "createPhi.H"

    autoPtr<compressible::turbulenceModel> turbulence
    (
        compressible::turbulenceModel::New(rho, U, phi, thermo)
    );

    turbulence->validate();

    IOdictionary populationBalanceProperties
    (
        IOobject
        (
            "populationBalanceProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    autoPtr<populationBalanceModel> populationBalance
    (
        populationBalanceModel::New
        (
            "populationBalance", populationBalanceProperties, phi
        )
    );

    const label celli = 0;
    const label nMoments = 4;

    const dictionary& coeffsDict =
        populationBalanceProperties.subDict("mixingPbeCoeffs");

    const scalar Cphi =
        coeffsDict.subDict("environmentMixingModel")
       .get<dimensionedScalar>("Cphi").value();

    const scalar epsilonByK =
        turbulence->epsilon()()[celli]/turbulence->k()()[celli];

    UPtrList<const volScalarField> xi(3);
    UPtrList<const volScalarField> mean(nMoments);
    UPtrList<const volScalarField> weighted(nMoments);

    forAll(xi, k)
    {
        xi.set
        (
            k,
            &mesh.lookupObject<volScalarField>
            (
                "moment." + Foam::name(k) + ".mixing"
            )
        );
    }

    forAll(mean, k)
    {
        mean.set
        (
            k,
            &mesh.lookupObject<volScalarField>
            (
                "moment." + Foam::name(k) + ".populationBalanceMeanMoments"
            )
        );

        weighted.set
        (
            k,
            &mesh.lookupObject<volScalarField>
            (
                "moment." + Foam::name(k)
              + ".populationBalanceMeanMomentsVariance"
            )
        );
    }

    // The population of the stream at one, and the state of the mixture
    // fraction the run starts from
    const scalar xiMean0 = xi[1][celli];
    const scalar xiVariance0 = xi[2][celli] - sqr(xiMean0);

    scalarList mu(nMoments);

    forAll(mu, k)
    {
        mu[k] = mean[k][celli]/xiMean0;
    }

    // The rate of change of the moments by nucleation, J times the share
    // c x_0^(k + q) of a nucleus: c = 1 and q = 0 for number densities,
    // c = pi/6 and q = 3 for volume fractions on a length
    scalarList S(nMoments, Zero);

    const bool nucleation = coeffsDict.get<Switch>("nucleation");

    if (nucleation)
    {
        const dictionary& nucleationDict =
            coeffsDict.subDict("nucleationModel");

        const scalar J =
            dimensionedScalar("nucleationRate", nucleationDict).value();
        const scalar x0 =
            dimensionedScalar("nucleationSize", nucleationDict).value();

        const bool fractions = (mean[0].dimensions() == dimless);

        if
        (
            fractions
         && mean[1].dimensions()/mean[0].dimensions() != dimLength
        )
        {
            FatalErrorInFunction
                << "The volume fractions of the case are on a length here"
                << exit(FatalError);
        }

        const scalar c = fractions ? constant::mathematical::pi/6.0 : 1.0;
        const label q = fractions ? 3 : 0;

        forAll(S, k)
        {
            S[k] = J*c*Foam::pow(x0, k + q);
        }

        Info<< "\nNucleation, J c x_0^(k + q): " << S << endl;
    }

    Info<< "\nTwo streams of mean mixture fraction " << xiMean0
        << " and variance " << xiVariance0 << ", Cphi epsilon/k "
        << Cphi*epsilonByK << nl
        << "Population of the stream at one: " << mu << nl << endl;

    scalar worstMean = 0;
    scalar worstWeighted = 0;
    scalar worstXi = 0;

    while (runTime.run())
    {
        runTime++;
        populationBalance->solve();

        const scalar t = runTime.value();

        // The second moment of the mixture fraction, exact and computed
        const scalar xiTwoExact =
            sqr(xiMean0) + xiVariance0*Foam::exp(-Cphi*epsilonByK*t);

        worstXi = max(worstXi, mag(xi[2][celli] - xiTwoExact)/xiTwoExact);

        forAll(mu, k)
        {
            const scalar meanExact = mu[k]*xiMean0 + S[k]*t;
            const scalar weightedExact = mu[k]*xiTwoExact + xiMean0*S[k]*t;

            worstMean =
                max(worstMean, mag(mean[k][celli] - meanExact)/meanExact);

            worstWeighted =
                max
                (
                    worstWeighted,
                    mag(weighted[k][celli] - weightedExact)/weightedExact
                );
        }

        if (runTime.timeIndex() % 100 == 0)
        {
            Info<< "  t = " << t << ": <xi^2> " << xi[2][celli]
                << " (exact " << xiTwoExact << "), <xi m_0>/mu_0 "
                << weighted[0][celli]/mu[0] << endl;
        }
    }

    label nFailed = 0;

    Info<< nl;

    auto check = [&nFailed]
    (
        const string& what,
        const scalar error,
        const scalar tolerance
    )
    {
        if (!(error <= tolerance))
        {
            Info<< "FAILED: " << what.c_str() << ", largest relative error "
                << error << " (tolerance " << tolerance << ")" << endl;

            nFailed++;
        }
        else
        {
            Info<< "OK: " << what.c_str() << " (" << error << ")" << endl;
        }
    };

    check
    (
        "the second moment of the mixture fraction decays at Cphi epsilon/k",
        worstXi,
        1e-8
    );

    check
    (
        nucleation
      ? "the mean moments grow by the nuclei, S_k t"
      : "the mean moments of a population that only mixes are constant",
        worstMean,
        1e-10
    );

    check
    (
        nucleation
      ? "the moments weighted by the mixture fraction follow its second "
        "moment and grow by <xi> S_k t"
      : "the moments weighted by the mixture fraction follow its second "
        "moment",
        worstWeighted,
        2e-3
    );

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of 3 checks failed." << nl
            << exit(FatalError);
    }

    Info<< nl << "End" << endl;

    return 0;
}


// ************************************************************************* //
