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

#include "Subramaniam.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace pseudoTurbulenceModels
{
    defineTypeNameAndDebug(Subramaniam, 0);
    addToRunTimeSelectionTable
    (
        pseudoTurbulenceModel,
        Subramaniam,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::Subramaniam
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    pseudoTurbulenceModel(dict, pair),
    maxRe_(dict.getOrDefault<scalar>("maxRe", 100))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::~Subramaniam()
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::epsS
(
    const orderedPair& pair
)
{
    return
        min
        (
            max(pair.dispersed().phaseAlpha(), dimensionedScalar(dimless, 0)),
            dimensionedScalar(dimless, 1)
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::share
(
    const orderedPair& pair
)
{
    const phaseState& d = pair.dispersed();

    return
        min
        (
            pair.alpha()/max(d.phaseAlpha(), d.residualAlpha()),
            dimensionedScalar(dimless, 1)
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::ReM
(
    const orderedPair& pair
)
{
    return (1 - epsS(pair))*pair.Re();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::bParallel
(
    const volScalarField& epsS,
    const volScalarField& ReM
)
{
    return
        0.523/(1 + 0.305*exp(-0.114*ReM))
       *exp(-3.511*epsS/(1 + 1.801*exp(-0.005*ReM)));
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::kPhase
(
    const orderedPair& pair
)
{
    const volScalarField epsS(Subramaniam::epsS(pair));
    const volScalarField epsG(1 - epsS);
    const volScalarField ReM(Subramaniam::ReM(pair));
    const volScalarField E(0.5*magSqr(pair.dispersed().U() - pair.continuous().U()));

    return E*(2*epsS + 2.5*epsS*pow3(epsG)*exp(-epsS*sqrt(ReM)));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::k
(
    const orderedPair& pair
) const
{
    tmp<volScalarField> tk(share(pair)*kPhase(pair));
    tk.ref().rename("kPT");

    return tk;
}


Foam::tmp<Foam::volSymmTensorField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::K
(
    const orderedPair& pair
) const
{
    const volScalarField epsS(Subramaniam::epsS(pair));
    const volScalarField ReM(Subramaniam::ReM(pair));
    const volScalarField bPar(bParallel(epsS, ReM));
    const volScalarField kShared(share(pair)*kPhase(pair));

    // R = 2 (b + I/3) k along the slip and across it, b_perp = -b_par/2
    tmp<volSymmTensorField> tR
    (
        axisymmetric
        (
            2*(bPar + 1.0/3.0)*kShared,
            2*(-0.5*bPar + 1.0/3.0)*kShared,
            pair.dispersed().U() - pair.continuous().U()
        )
    );
    tR.ref().rename("RPT");

    return tR;
}


Foam::tmp<Foam::volSymmTensorField>
Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam::alphaPT
(
    const orderedPair& pair,
    const volScalarField& alphaMolecular
) const
{
    const scalar pi = constant::mathematical::pi;

    // The diffusivity is evaluated within the range of its fit, in the
    // fraction, where its Nusselt number diverges as eps_g^-3, and in the
    // Reynolds number
    const volScalarField epsS
    (
        min(Subramaniam::epsS(pair), dimensionedScalar(dimless, 0.5))
    );
    const volScalarField epsG(1 - epsS);

    const volScalarField ReM
    (
        min(Subramaniam::ReM(pair), dimensionedScalar(dimless, maxRe_))
    );

    const volScalarField Pr
    (
        pair.continuous().nu()
       /max
        (
            alphaMolecular,
            dimensionedScalar(alphaMolecular.dimensions(), VSMALL)
        )
    );

    // The Nusselt number of Sun et al. (2015), and the correction of the
    // phase-averaged temperature to the bulk one, both part of the fit
    const volScalarField Nu
    (
        (-0.46 + 1.77*epsG + 0.69*sqr(epsG))/pow3(epsG)
      + (1.37 - 2.4*epsG + 1.2*sqr(epsG))*pow(ReM, 0.7)*cbrt(Pr)
    );

    const volScalarField theta
    (
        1 - 1.6*epsS*epsG - 3*epsS*pow4(epsG)*exp(-pow(ReM, 0.4)*epsS)
    );

    // The fraction floored in the denominator; the diffusivity vanishes
    // with it as eps_s^(3/4)
    const volScalarField epsSFloored
    (
        max(epsS, dimensionedScalar(dimless, VSMALL))
    );

    const volScalarField alphaPar
    (
        alphaMolecular
       *1.4*ReM*(ReM + 1.4)*Pr
       *(
            epsG*(-5.11*epsS + 10.1*sqr(epsS) - 10.85*pow3(epsS))
          + 1 - exp(-10.96*epsS)
        )
       *exp(-0.002089*ReM)
       /(
            3*pi*sqr(epsG)*Nu
           *(
                1.17*epsSFloored
              - 0.2021*sqrt(epsSFloored)
              + 0.08568*sqrt(sqrt(epsSFloored))
            )
           *theta
        )
    );

    const volScalarField bPar(bParallel(epsS, ReM));

    tmp<volSymmTensorField> talpha
    (
        axisymmetric
        (
            share(pair)*alphaPar,
            share(pair)*alphaPar*(1 - 1.5*bPar)/(1 + 3*bPar),
            pair.dispersed().U() - pair.continuous().U()
        )
    );
    talpha.ref().rename("alphaPT");

    return talpha;
}


// ************************************************************************* //
