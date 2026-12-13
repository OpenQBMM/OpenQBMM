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
    Test-MixingKernels

Description
    Checks the mixing kernels on the moments of a mixture fraction on
    [0, 1] in one cell of homogeneous turbulence, where their effect is
    known in closed form.

    The zero-order moment is one and stays one. Both kernels conserve the
    mean, and both take the variance down at the rate of the interaction by
    exchange with the mean (IEM),

    \f[
        \frac{d \langle \xi'^2 \rangle}{dt}
      = - C_\phi \frac{\varepsilon}{k} \langle \xi'^2 \rangle,
    \f]

    with Cphi = 2. The Fokker-Planck kernel satisfies this whatever its
    coefficient Cmixing, which only changes the shape of the distribution:
    the cases FokkerPlanck and FokkerPlanckC3 run it with Cmixing = 1 and 3
    and must decay at the same rate as IEM.

    The IEM kernel moves every fluid element towards the mean at the rate
    Cphi epsilon/(2 k), so that the central moment of order j decays at j
    times that rate and every moment is known in closed form from the
    initial ones. The moments of order three and four are checked against
    it: the source of a moment is closed in the moment below it, and only
    the higher moments reveal whether the stages of the integration
    evaluate the sources of all the moments at the same state. The
    Fokker-Planck kernel gives the higher moments another evolution, which
    is not checked.

    The zero-order moment and the relative change of the mean must stay
    below 1e-10 over the twenty steps, round-off; the relative error of the
    variance, and of the third and fourth moments with IEM, below 1e-9, the
    accuracy to which the ODE solver integrates the source at the
    tolerances of the case. A kernel mixing at twice the rate misses the
    variance by 0.9.

    The initial population lies almost entirely in the two pure streams,
    with one node at a mixture fraction of zero. That node carries its
    weight: a mixture fraction of zero is a pure stream, not an empty size
    class, and the kernels assume a zero-order moment of one.

    The case IEMkOmega runs IEM with the k-omega model, which does not
    solve for epsilon and builds it as a temporary field when asked for it.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "psiThermo.H"
#include "turbulentFluidThermoModel.H"
#include "hexCellFvMesh.H"
#include "mixingModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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

    // The kernels take k and epsilon from the turbulence model, which is not
    // corrected here: the turbulence stays as the case gives it
    autoPtr<compressible::turbulenceModel> turbulence
    (
        compressible::turbulenceModel::New(rho, U, phi, thermo)
    );

    turbulence->validate();

    IOdictionary mixingProperties
    (
        IOobject
        (
            "mixingProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    autoPtr<mixingModel> mixing
    (
        mixingModel::New("mixing", mixingProperties, phi)
    );

    const label celli = 0;

    const dictionary& kernelDict =
        mixingProperties.subDict("turbulentMixingCoeffs")
       .subDict("mixingKernel");

    const scalar Cphi =
        kernelDict.getOrDefault<dimensionedScalar>
        (
            "Cphi",
            dimensionedScalar("Cphi", dimless, 2.0)
        ).value();

    const scalar epsilonByK =
        turbulence->epsilon()()[celli]/turbulence->k()()[celli];

    const volScalarField& m0 =
        mesh.lookupObject<volScalarField>("moment.0.mixing");

    const volScalarField& m1 =
        mesh.lookupObject<volScalarField>("moment.1.mixing");

    const volScalarField& m2 =
        mesh.lookupObject<volScalarField>("moment.2.mixing");

    const scalar mean0 = m1[celli]/m0[celli];
    const scalar variance0 = m2[celli]/m0[celli] - sqr(mean0);

    // The moments up to order four: those of order three and four are
    // checked with IEM, for which they are known in closed form
    const bool isIEM = (kernelDict.get<word>("mixingKernel") == "IEM");
    const label nHigher = 5;

    UPtrList<const volScalarField> m(nHigher);

    for (label k = 0; k < nHigher; k++)
    {
        m.set
        (
            k,
            &mesh.lookupObject<volScalarField>
            (
                "moment." + Foam::name(k) + ".mixing"
            )
        );
    }

    auto binomial = [](const label n, const label j)
    {
        scalar b = 1;

        for (label i = 1; i <= j; i++)
        {
            b *= scalar(n - j + i)/scalar(i);
        }

        return b;
    };

    // Central moments of the initial distribution
    scalarList central0(nHigher, Zero);

    for (label k = 0; k < nHigher; k++)
    {
        for (label j = 0; j <= k; j++)
        {
            central0[k] +=
                binomial(k, j)*m[j][celli]/m0[celli]*pow(-mean0, k - j);
        }
    }

    Info<< "\nMixing kernel " << kernelDict.get<word>("mixingKernel")
        << ", Cphi " << Cphi << ", epsilon/k " << epsilonByK << nl
        << "Mean " << mean0 << ", variance " << variance0 << nl << endl;


    // * * * * * * * * * * * * * * * * The steps * * * * * * * * * * * * * //

    const label nSteps = 20;

    // The zero-order moment and the mean move by round-off only; the
    // variance is integrated to the accuracy of the ODE solver at the
    // tolerances of the case. A kernel mixing at twice the rate misses the
    // variance by 0.9.
    const scalar conservationTolerance = 1.0e-10;
    const scalar decayTolerance = 1.0e-9;

    scalar worstM0 = 0;
    scalar worstMean = 0;
    scalar worstDecay = 0;
    scalar worstHigher = 0;

    for (label stepi = 0; stepi < nSteps; stepi++)
    {
        runTime++;
        mixing->solve();

        const scalar t = runTime.value();

        const scalar mean = m1[celli]/max(m0[celli], VSMALL);
        const scalar variance = m2[celli]/max(m0[celli], VSMALL) - sqr(mean);
        const scalar expected = variance0*Foam::exp(-Cphi*epsilonByK*t);

        const scalar errorM0 = mag(m0[celli] - 1.0);
        const scalar errorMean = mag(mean - mean0)/mean0;
        const scalar errorDecay = mag(variance - expected)/expected;

        Info<< "  t = " << t
            << ": m0 " << m0[celli]
            << ", mean " << mean
            << ", variance " << variance
            << " (expected " << expected
            << ", error " << errorDecay << ")" << endl;

        if (isIEM)
        {
            // Every element is at mean + (xi(0) - mean) exp(-omega t)
            const scalar omega = 0.5*Cphi*epsilonByK;

            for (label k = 3; k < nHigher; k++)
            {
                scalar exact = 0;

                for (label j = 0; j <= k; j++)
                {
                    exact +=
                        binomial(k, j)*central0[j]*Foam::exp(-j*omega*t)
                       *pow(mean0, k - j);
                }

                worstHigher =
                    max
                    (
                        worstHigher,
                        mag(m[k][celli]/m0[celli] - exact)/exact
                    );
            }
        }

        worstM0 = max(worstM0, errorM0);
        worstMean = max(worstMean, errorMean);
        worstDecay = max(worstDecay, errorDecay);
    }


    // * * * * * * * * * * * * * * * * The checks * * * * * * * * * * * * * //

    label nFailed = 0;

    Info<< nl;

    if (!(worstM0 <= conservationTolerance))
    {
        Info<< "FAILED: the zero-order moment moved from one by "
            << worstM0 << endl;
        nFailed++;
    }
    else
    {
        Info<< "OK: the zero-order moment stays one (" << worstM0 << ")"
            << endl;
    }

    if (!(worstMean <= conservationTolerance))
    {
        Info<< "FAILED: the mean moved by " << worstMean << endl;
        nFailed++;
    }
    else
    {
        Info<< "OK: the mean is conserved (" << worstMean << ")" << endl;
    }

    if (!(worstDecay <= decayTolerance))
    {
        Info<< "FAILED: the variance does not decay at Cphi epsilon/k, "
            << "largest relative error " << worstDecay << endl;
        nFailed++;
    }
    else
    {
        Info<< "OK: the variance decays at Cphi epsilon/k ("
            << worstDecay << ")" << endl;
    }

    if (isIEM)
    {
        if (!(worstHigher <= decayTolerance))
        {
            Info<< "FAILED: the moments of order three and four are not "
                << "those of elements drawn to the mean, largest relative "
                << "error " << worstHigher << endl;
            nFailed++;
        }
        else
        {
            Info<< "OK: the moments of order three and four are those of "
                << "elements drawn to the mean (" << worstHigher << ")"
                << endl;
        }
    }

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << (isIEM ? 4 : 3) << " checks failed." << nl
            << exit(FatalError);
    }

    Info<< nl << "End" << endl;

    return 0;
}


// ************************************************************************* //
