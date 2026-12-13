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

#include "heatFluxPartitionModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(heatFluxPartitionModel, 0);
    defineRunTimeSelectionTable(heatFluxPartitionModel, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatFluxPartitionModel::heatFluxPartitionModel
(
    const dictionary&
)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatFluxPartitionModel::~heatFluxPartitionModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::heatFluxPartitionModel>
Foam::interfacialTransfer::heatFluxPartitionModel::New
(
    const dictionary& dict
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting heatFluxPartitionModel: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "heatFluxPartitionModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::heatFluxPartitionModel::wettedShare
(
    const volScalarField& alpha
)
{
    const volScalarField excess(alpha - 0.2);

    return volScalarField::New
    (
        "wettedShare",
        pos0(excess)*(1 - 0.5*exp(-20*excess))
      + neg(excess)*0.5*pow4(alpha/0.2)
    );
}


Foam::scalar
Foam::interfacialTransfer::heatFluxPartitionModel::wallTemperature
(
    const nucleationSiteDensityModel& sites,
    const scalar Tsat,
    const scalar Tupper,
    const scalar d,
    const scalar Al,
    const scalar hc,
    const scalar hq,
    const scalar Tc,
    const scalar rhoL,
    const scalar rhoV,
    const scalar sigma,
    const scalar f,
    const scalar L,
    const scalar qw,
    const scalar fL,
    const scalar hG,
    const scalar TG
) const
{
    auto residualAt = [&](const scalar T)
    {
        return
            residual
            (
                T,
                sites.N(T, Tsat, rhoL, rhoV, sigma, L),
                d, Al, hc, hq, Tc, rhoV, f, L, qw, fL, hG, TG
            );
    };

    // The bracket: saturation, where the partition is below the flux, and
    // the temperature of the wall without boiling, its distance above
    // saturation doubled until the partition carries the flux there. The
    // boiling adds to the conduction, so the wall at Tupper usually
    // carries the flux, but not where the quenching cools the wall less
    // than its conduction
    scalar a = Tsat;
    scalar b = Foam::max(Tupper, Tsat + 1);

    for (label iter = 0; iter < 60 && residualAt(b) < 0; iter++)
    {
        b = Tsat + 2*(b - Tsat);
    }

    for (label iter = 0; iter < 100; iter++)
    {
        const scalar T = 0.5*(a + b);

        if (residualAt(T) < 0)
        {
            a = T;
        }
        else
        {
            b = T;
        }

        if (b - a < 1e-8*b)
        {
            break;
        }
    }

    return 0.5*(a + b);
}


// ************************************************************************* //
