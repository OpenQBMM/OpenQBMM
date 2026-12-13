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

#include "noPseudoTurbulence.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace pseudoTurbulenceModels
{
    defineTypeNameAndDebug(noPseudoTurbulence, 0);
    addToRunTimeSelectionTable
    (
        pseudoTurbulenceModel,
        noPseudoTurbulence,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::pseudoTurbulenceModels::noPseudoTurbulence::
noPseudoTurbulence
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    pseudoTurbulenceModel(dict, pair)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::pseudoTurbulenceModels::noPseudoTurbulence::
~noPseudoTurbulence()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::pseudoTurbulenceModels::noPseudoTurbulence::k
(
    const orderedPair& pair
) const
{
    return
        volScalarField::New
        (
            "kPT",
            pair.mesh(),
            dimensionedScalar(dimK, Zero)
        );
}


Foam::tmp<Foam::volSymmTensorField>
Foam::interfacialTransfer::pseudoTurbulenceModels::noPseudoTurbulence::K
(
    const orderedPair& pair
) const
{
    return
        volSymmTensorField::New
        (
            "RPT",
            pair.mesh(),
            dimensionedSymmTensor(dimK, Zero)
        );
}


Foam::tmp<Foam::volSymmTensorField>
Foam::interfacialTransfer::pseudoTurbulenceModels::noPseudoTurbulence::alphaPT
(
    const orderedPair& pair,
    const volScalarField& alphaMolecular
) const
{
    return
        volSymmTensorField::New
        (
            "alphaPT",
            pair.mesh(),
            dimensionedSymmTensor(alphaMolecular.dimensions(), Zero)
        );
}


// ************************************************************************* //
