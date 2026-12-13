/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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

#include "RanzMarshall.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{
    defineTypeNameAndDebug(RanzMarshall, 0);
    addToRunTimeSelectionTable(heatTransferModel, RanzMarshall, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModels::RanzMarshall::RanzMarshall
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    heatTransferModel(dict, pair)
{
    if (side() != interfaceSide::continuous)
    {
        FatalIOErrorInFunction(dict)
            << "The correlation of Ranz and Marshall is that of the phase "
            << "around a sphere, the continuous side of the interface."
            << nl << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModels::RanzMarshall::~RanzMarshall()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::heatTransferModels::RanzMarshall::H
(
    const orderedPair& pair
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    const volScalarField Re(mag(d.U() - c.U())*d.d()/c.nu());
    const volScalarField Pr(c.Cp()*c.rho()*c.nu()/c.kappa());

    const volScalarField Nu(2 + 0.6*sqrt(Re)*cbrt(Pr));

    return Nu*c.kappa()/d.d();
}


// ************************************************************************* //
