/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2026 Alberto Passalacqua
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

#include "fvQuadraturePatch.H"
#include "IOmanip.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fvQuadraturePatch, 0);
    defineRunTimeSelectionTable(fvQuadraturePatch, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fvQuadraturePatch::fvQuadraturePatch
(
    const fvPatch& patch,
    const dictionary& dict,
    const velocityQuadratureApproximation& quadrature,
    PtrList<surfaceVelocityNode>& nodesOwn,
    PtrList<surfaceVelocityNode>& nodesNei
)
:
    patch_(patch),
    patchi_(patch_.index()),
    quadrature_(quadrature),
    nodesOwn_(nodesOwn),
    nodesNei_(nodesNei)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fvQuadraturePatch::~fvQuadraturePatch()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fvQuadraturePatch::copyWeightsFromCells()
{
    // The scalar abscissae are not touched here: the advection scheme gives
    // both sides of a face of a patch with cellSide() those of the cell
    // next to it, so that the weight, the velocity and the scalars of a
    // node on the face belong to one quadrature, that of the cell
    const PtrList<volVelocityNode>& nodes = quadrature_.nodes();

    forAll(nodes, nodei)
    {
        const scalarField w
        (
            nodes[nodei].weight().boundaryField()[patchi_].patchInternalField()
        );

        nodesOwn_[nodei].weight().boundaryFieldRef()[patchi_] = w;
        nodesNei_[nodei].weight().boundaryFieldRef()[patchi_] = w;
    }
}


// ************************************************************************* //
