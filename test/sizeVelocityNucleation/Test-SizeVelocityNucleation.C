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
    Test-SizeVelocityNucleation

Description
    Checks the source that the nucleation of particles adds to the moments
    of a size-velocity population balance.

    The nuclei form out of the continuous phase and, at their size, follow
    it without slip: they are born with its velocity Uc, and in velocity
    space the source is a delta at Uc. The weights of the case are volume
    fractions and its size coordinate x is a diameter, so that the moments
    carry the volume of the particles, pi x^3/6, and a nucleus adds its
    volume times x^k. The moment of order (k, i, j) gains per unit time
    \f[
        \frac{\pi}{6} J x_N^{k + 3} U_{c,x}^i U_{c,y}^j,
    \f]
    J the rate of the constant nucleation model and x_N the size of a
    nucleus, both read from the dictionary of the case, so that the source
    is checked against its formula rather than against the model.

    The case runs one step of the population balance in one cell, with
    nucleation as its only source and the explicit Euler step of the
    realizable ODE solver, so that the change of a moment over the step is
    its source times the step. The checks, each to a relative 1e-8, the
    round-off of the step:

    - the change of every moment the case carries is dt times the source
      above;
    - the change of the moment of order zero is dt J pi x_N^3/6, the volume
      of the nuclei;
    - the change of each moment of order one in velocity, over that of the
      moment of order zero, is the component of Uc.

    The moment set of the case is also built with the entry
    sizeVelocityClosure added to its inversion, which has to be refused:
    the closure whose moments the case carries is named by
    transportedMoments.

    Run from the testCase directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fieldMomentInversion.H"
#include "populationBalanceModel.H"
#include "fundamentalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;


//- Compare a computed value with the one expected, relative to a scale
void compare
(
    const scalar computed,
    const scalar expected,
    const scalar scale,
    const string& what,
    const scalar tolerance = 1.0e-8
)
{
    nChecks++;

    const scalar error = mag(computed - expected)/max(mag(scale), VSMALL);

    // A value that is not a number fails the first comparison and an
    // infinite one the second
    if (computed == computed && mag(computed) <= VGREAT && error <= tolerance)
    {
        Info<< "  OK: \"" << what.c_str() << "\" (relative error "
            << error << ")" << nl;

        return;
    }

    nFailed++;

    Info<< "  FAILED: \"" << what.c_str() << "\"" << nl
        << "      computed " << computed << ", expected " << expected
        << ", relative error " << error << nl;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    // The global namespace declares pow and sqrt too, which makes a call
    // with plain scalars ambiguous
    using Foam::pow;
    using Foam::sqrt;

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // The velocity of the gas, which the nuclei are born with; the
    // population balance looks it up in the registry
    volVectorField Uc
    (
        IOobject
        (
            "U.gas",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    // The flux the population balance is built with, zero: the case lives
    // in one cell and nothing is transported
    surfaceScalarField phi
    (
        IOobject
        (
            "phi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("phi", dimVolume/dimTime, Zero)
    );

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

    // The orders of the moments the case carries, as its
    // quadratureProperties lists them
    labelListList momentOrders;
    labelListList nodeIndexes;

    const IOdictionary quadratureProperties
    (
        IOobject
        (
            "quadratureProperties.populationBalance",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    fieldMomentInversion::momentSet
    (
        quadratureProperties,
        momentOrders,
        nodeIndexes
    );

    // The same set with the entry sizeVelocityClosure, which is refused
    {
        dictionary withClosure(quadratureProperties);

        withClosure.subDict("basicMultivariateMomentInversion").add
        (
            "sizeVelocityClosure",
            word("CHyQMOMPlus")
        );

        const string what("the entry sizeVelocityClosure is refused");

        nChecks++;

        const bool oldThrowing = FatalError.throwing(true);
        const bool oldIOThrowing = FatalIOError.throwing(true);
        bool refused = false;

        try
        {
            labelListList orders;
            labelListList nodes;

            fieldMomentInversion::momentSet(withClosure, orders, nodes);
        }
        catch (const Foam::error& err)
        {
            refused =
                err.message().find("sizeVelocityClosure") != string::npos;
        }

        FatalError.throwing(oldThrowing);
        FatalIOError.throwing(oldIOThrowing);

        if (refused)
        {
            Info<< "  OK: \"" << what.c_str() << "\"" << nl;
        }
        else
        {
            nFailed++;

            Info<< "  FAILED: \"" << what.c_str() << "\"" << nl;
        }
    }

    auto momentName = [](const labelList& order)
    {
        word w;

        forAll(order, dimi)
        {
            if (dimi > 0)
            {
                w += '_';
            }

            w += Foam::name(order[dimi]);
        }

        return IOobject::groupName
        (
            IOobject::groupName("moment", w), "populationBalance"
        );
    };

    scalarList before(momentOrders.size(), Zero);

    forAll(momentOrders, mi)
    {
        before[mi] =
            mesh.lookupObject<volScalarField>
            (
                momentName(momentOrders[mi])
            )[celli];
    }


    // * * * * * * * * * * * * * * * * The step * * * * * * * * * * * * * * //

    runTime++;

    populationBalance->solve();

    const scalar dt = runTime.deltaTValue();

    scalarList after(momentOrders.size(), Zero);

    forAll(momentOrders, mi)
    {
        after[mi] =
            mesh.lookupObject<volScalarField>
            (
                momentName(momentOrders[mi])
            )[celli];
    }


    // * * * * * * * * * * * * * * What is expected * * * * * * * * * * * * //

    // The rate of the nucleation model and the size of a nucleus, read
    // from the dictionary of the case rather than from the model
    const dictionary& nucleationDict =
        populationBalanceProperties.subDict("sizeVelocityCoeffs")
       .subDict("nucleationModel");

    const scalar J =
        dimensionedScalar("nucleationRate", nucleationDict).value();

    const scalar xNucleation =
        dimensionedScalar("nucleationSize", nucleationDict).value();

    Info<< "\nNuclei of " << xNucleation << " m, "
        << J << " of them per cubic metre and second" << nl;


    // * * * * * * * * * * * * * * * * The checks * * * * * * * * * * * * * //

    Info<< "\nThe source of nucleation" << endl;

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];

        // The weights are volume fractions and the size is a diameter,
        // so a nucleus adds its volume, pi x^3/6, times x^k
        scalar expected =
            dt*J*constant::mathematical::pi/6.0
           *pow(xNucleation, order[0] + 3);

        for (label cmpt = 0; cmpt < 2; cmpt++)
        {
            expected *= pow(Uc[celli][cmpt], order[cmpt + 1]);
        }

        compare
        (
            after[mi] - before[mi],
            expected,
            expected,
            "the moment of order " + Foam::name(order[0])
          + " " + Foam::name(order[1]) + " " + Foam::name(order[2])
          + " gains J*(pi/6)*x^(k + 3)*Uc^(i,j)"
        );
    }

    // The two properties the source rests on, checked on their own so that
    // a failure says which of them is broken: the volume of the nuclei and
    // the velocity they are born with
    const scalar volumeNuclei =
        dt*J*constant::mathematical::pi/6.0*pow3(xNucleation);

    compare
    (
        after[0] - before[0],
        volumeNuclei,
        volumeNuclei,
        "nucleation adds volume where the weights are volume fractions"
    );

    {
        // The velocity the nuclei are born with, recovered from the two
        // moments of order one in velocity
        const label iUx = momentOrders.find(labelList({0, 1, 0}));
        const label iUy = momentOrders.find(labelList({0, 0, 1}));

        compare
        (
            (after[iUx] - before[iUx])/(after[0] - before[0]),
            Uc[celli].x(),
            Uc[celli].x(),
            "the nuclei are born with the velocity of the continuous phase, "
            "first component"
        );

        compare
        (
            (after[iUy] - before[iUy])/(after[0] - before[0]),
            Uc[celli].y(),
            Uc[celli].y(),
            "the nuclei are born with the velocity of the continuous phase, "
            "second component"
        );
    }


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< nl;

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nChecks << " checks failed."
            << exit(FatalError);
    }

    Info<< nChecks << " checks passed." << nl << endl;

    Info<< "End" << endl;

    return 0;
}


// ************************************************************************* //
