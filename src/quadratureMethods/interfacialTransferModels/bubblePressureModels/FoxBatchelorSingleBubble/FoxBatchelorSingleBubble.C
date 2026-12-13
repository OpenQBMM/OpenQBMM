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

\*---------------------------------------------------------------------------*/

#include "FoxBatchelorSingleBubble.H"
#include "dragModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace bubblePressureModels
{
    defineTypeNameAndDebug(FoxBatchelorSingleBubble, 0);
    addToRunTimeSelectionTable
    (
        bubblePressureModel,
        FoxBatchelorSingleBubble,
        dictionary
    );
}
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::bubblePressureModels::FoxBatchelorSingleBubble::
FoxBatchelorSingleBubble
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    bubblePressureModel(dict, pair),
    alphaClosePacking_(dict.getOrDefault<scalar>("alphaClosePacking", 0.62)),
    restitution_(dict.getOrDefault<scalar>("restitution", 1)),
    tolerance_(dict.getOrDefault<scalar>("tolerance", 1e-6)),
    maxIter_(dict.getOrDefault<label>("maxIter", 50))
{
    if (alphaClosePacking_ <= 0 || alphaClosePacking_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "alphaClosePacking = " << alphaClosePacking_
            << " is not in (0, 1]" << nl << exit(FatalIOError);
    }

    if (restitution_ < 0 || restitution_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "restitution = " << restitution_
            << " is not in [0, 1]" << nl << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * Private Member Functions * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::FoxBatchelorSingleBubble::
terminalSlip
(
    const orderedPair& pair,
    const dragModel& drag,
    const volScalarField& alphaSwarm
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();
    const dimensionedVector& gravity = g(pair);

    // The buoyancy of a bubble in the mixture per unit volume of bubbles
    // [N/m^3]
    const volScalarField buoyancy
    (
        "buoyancy",
        (1 - alphaSwarm)*mag(c.rho() - d.rho())*mag(gravity)
    );

    const dimensionedVector gHat
    (
        gravity/max(mag(gravity), dimensionedScalar(dimAcceleration, SMALL))
    );

    // Where the cell holds no bubbles their diameter is nil, the drag of a
    // bubble is not defined and the slip is nil; the diameter is floored
    // only so that the drag of the trial state is finite there
    const dimensionedScalar dSmall(dimLength, SMALL);

    const volScalarField present(pos(d.d() - dSmall));

    const volScalarField dTrial("dTrial", max(d.d(), dSmall));

    // The terminal slip [m/s], from 0.2 m/s, and the trial state of the
    // bubbles: a swarm of holdup alphaSwarm rising against gravity at it
    auto tu = tmp<volScalarField>::New
    (
        IOobject
        (
            "uTerminal",
            pair.mesh().time().timeName(),
            pair.mesh()
        ),
        present*dimensionedScalar(dimVelocity, 0.2)
    );
    volScalarField& u = tu.ref();

    volVectorField UTrial("UTrial", c.U() - u*gHat);

    const phaseState trial
    (
        d.name(),
        alphaSwarm,
        alphaSwarm,
        dTrial,
        UTrial,
        d.rho(),
        d.nu(),
        d.residualAlpha(),
        d.nNodes()
    );

    const orderedPair trialPair(trial, c);

    const dimensionedScalar KiSmall(dimDensity/dimTime, SMALL);
    const dimensionedScalar uSmall(dimVelocity, SMALL);

    // The fixed point of Ki(u) u = buoyancy, stopped on the largest
    // relative change of the slip over the mesh, tolerance, or after
    // maxIter steps, of which the user is warned
    scalar change = GREAT;

    for (label iter = 0; iter < maxIter_; iter++)
    {
        const volScalarField uNew
        (
            sqrt(u*buoyancy/max(drag.Ki(trialPair), KiSmall))
        );

        change = gMax(volScalarField(mag(uNew - u)/max(uNew, uSmall)));

        u = uNew;
        UTrial = c.U() - u*gHat;

        if (change < tolerance_)
        {
            break;
        }
    }

    if (change >= tolerance_)
    {
        WarningInFunction
            << "terminal slip of " << d.name()
            << " not converged in maxIter = " << maxIter_
            << " steps, max change = " << change << endl;
    }

    return tu;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::FoxBatchelorSingleBubble::S
(
    const orderedPair& pair,
    const dragModel& drag
) const
{
    // A single bubble: the drag of the pair's model on a phase of zero
    // volume fraction, its swarm correction at its dilute value, against
    // the buoyancy of the bubble in the liquid alone
    const volScalarField alphaSingle
    (
        IOobject
        (
            "alphaSingle",
            pair.mesh().time().timeName(),
            pair.mesh()
        ),
        pair.mesh(),
        dimensionedScalar(dimless, Zero)
    );

    return sqr(terminalSlip(pair, drag, alphaSingle));
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::FoxBatchelorSingleBubble::P
(
    const orderedPair& pair,
    const dragModel& drag
) const
{
    // The holdup over its close packing, unbounded above, and its cube
    // root
    const volScalarField x
    (
        max(pair.dispersed().phaseAlpha(), scalar(0))/alphaClosePacking_
    );
    const volScalarField c(cbrt(x));

    // H (1 + 2 (1 + e) alpha g0) with H g0 = x (1 + c + c^2), continued
    // through close packing, and alpha = alpha_cp x
    return
        S(pair, drag)
       *x
       *(
            (1 - x)
          + 2*(1 + restitution_)*alphaClosePacking_*x*(1 + c + sqr(c))
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::FoxBatchelorSingleBubble::G
(
    const volScalarField& alpha
) const
{
    const volScalarField x(max(alpha, scalar(0))/alphaClosePacking_);
    const volScalarField c(cbrt(x));

    // alpha x [(1 - x) + 2 (1 + e) alpha_cp x (1 + c + c^2)] for every x
    return
        max(alpha, scalar(0))
       *x
       *(
            (1 - x)
          + 2*(1 + restitution_)*alphaClosePacking_*x*(1 + c + sqr(c))
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::FoxBatchelorSingleBubble::
dGdAlpha
(
    const volScalarField& alpha
) const
{
    const volScalarField x(max(alpha, scalar(0))/alphaClosePacking_);
    const volScalarField c(cbrt(x));

    // G = alpha_cp [x^2 (1 - x) + 2 (1 + e) alpha_cp (x^3 + x^(10/3)
    // + x^(11/3))], differentiated in x over alpha_cp, for every x
    return
        x*(2 - 3*x)
      + 2*(1 + restitution_)*alphaClosePacking_
       *sqr(x)*(3 + 10.0/3.0*c + 11.0/3.0*sqr(c));
}


// ************************************************************************* //
