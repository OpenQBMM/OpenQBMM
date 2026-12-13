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

#include "nearWallAspectRatio.H"
#include "wallDist.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace aspectRatioModels
{
    defineTypeNameAndDebug(nearWallAspectRatio, 0);
    addToRunTimeSelectionTable
    (
        aspectRatioModel,
        nearWallAspectRatio,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::aspectRatioModels::nearWallAspectRatio::
nearWallAspectRatio
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    aspectRatioModel(dict, pair),
    E0_("E0", dimless, dict),
    C_("C", dimless, dict.getOrDefault<scalar>("C", 0.35))
{
    if (E0_.value() <= 0 || E0_.value() > 1)
    {
        FatalIOErrorInFunction(dict)
            << "E0 = " << E0_.value() << " is not in (0, 1]"
            << exit(FatalIOError);
    }

    if (C_.value() < 0)
    {
        FatalIOErrorInFunction(dict)
            << "C = " << C_.value() << " is negative"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::aspectRatioModels::nearWallAspectRatio::
~nearWallAspectRatio()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::aspectRatioModels::nearWallAspectRatio::E
(
    const orderedPair& pair
) const
{
    const fvMesh& mesh = pair.mesh();
    const volScalarField& y = wallDist::New(mesh).y();
    const volScalarField& d = pair.dispersed().d();

    return volScalarField::New
    (
        "E",
        max(scalar(1) - C_*y/max(d, dimensionedScalar(dimLength, SMALL)), E0_)
    );
}


// ************************************************************************* //
