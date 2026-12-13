/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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

#include "TomiyamaWallLubrication.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace wallLubricationModels
{
    defineTypeNameAndDebug(TomiyamaWallLubrication, 0);
    addToRunTimeSelectionTable
    (
        wallLubricationModel,
        TomiyamaWallLubrication,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::wallLubricationModels::TomiyamaWallLubrication::
TomiyamaWallLubrication
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    wallLubricationModel(dict, pair),
    sigma_(pair.sigma()),
    D_("D", dimLength, dict)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::wallLubricationModels::TomiyamaWallLubrication::
~TomiyamaWallLubrication()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volVectorField>
Foam::interfacialTransfer::wallLubricationModels::TomiyamaWallLubrication::Fi
(
    const orderedPair& pair
) const
{
    const volVectorField Ur(pair.dispersed().U() - pair.continuous().U());
    const volVectorField& n = nWall(pair.mesh());
    const volScalarField& y = yWall(pair.mesh());

    const volScalarField Eo(pair.Eo(sigma_, g(pair)));

    const volScalarField Cw
    (
        pos0(Eo - 1)*neg(Eo - 5)*exp(-0.933*Eo + 0.179)
      + pos0(Eo - 5)*neg(Eo - 33)*(0.00599*Eo - 0.0187)
      + pos0(Eo - 33)*0.179
    );

    return zeroGradWalls
    (
        Cw*0.5*pair.dispersed().d()*(1/sqr(y) - 1/sqr(D_ - y))
       *pair.continuous().rho()
       *magSqr(Ur - (Ur & n)*n)
       *n
    );
}


// ************************************************************************* //
