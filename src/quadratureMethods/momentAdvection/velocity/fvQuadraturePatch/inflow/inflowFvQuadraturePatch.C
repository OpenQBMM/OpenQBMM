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

#include "inflowFvQuadraturePatch.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(inflowFvQuadraturePatch, 0);

    addToRunTimeSelectionTable
    (
        fvQuadraturePatch,
        inflowFvQuadraturePatch,
        dictionary
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::inflowFvQuadraturePatch::inflowFvQuadraturePatch
(
    const fvPatch& patch,
    const dictionary& dict,
    const velocityQuadratureApproximation& quadrature,
    PtrList<surfaceVelocityNode>& nodesOwn,
    PtrList<surfaceVelocityNode>& nodesNei
)
:
    fvQuadraturePatch(patch, dict, quadrature, nodesOwn, nodesNei),
    outflow_(dict.getOrDefault<bool>("outflow", false))
{
    // The distribution that enters is the one of the moments of the patch,
    // which must therefore be given there and not computed
    const volVelocityMomentFieldSet& moments = quadrature_.moments();

    forAll(moments, mi)
    {
        const fvPatchScalarField& mp = moments[mi].boundaryField()[patchi_];

        if (!mp.fixesValue())
        {
            FatalErrorInFunction
                << "The moments of " << quadrature_.name() << " enter "
                << "through patch " << patch_.name() << " as the patch "
                << "gives them, but " << moments[mi].name() << " is "
                << mp.type() << " there." << nl
                << "    Every moment of an inflow patch must fix its value, "
                << "as fixedValue does." << nl << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::inflowFvQuadraturePatch::~inflowFvQuadraturePatch()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::inflowFvQuadraturePatch::update()
{
    if (!patch_.size())
    {
        return;
    }

    const PtrList<volVelocityNode>& nodes = quadrature_.nodes();

    forAll(nodes, nodei)
    {
        const volVelocityNode& node = nodes[nodei];
        surfaceVelocityNode& nodeOwn = nodesOwn_[nodei];
        surfaceVelocityNode& nodeNei = nodesNei_[nodei];

        const fvPatchScalarField& w = node.weight().boundaryField()[patchi_];
        const fvPatchVectorField& U =
            node.velocityAbscissae().boundaryField()[patchi_];

        // The inner side: the nodes of the cells next to the faces
        nodeOwn.weight().boundaryFieldRef()[patchi_] = w.patchInternalField();

        if (outflow_)
        {
            nodeOwn.velocityAbscissae().boundaryFieldRef()[patchi_] =
                U.patchInternalField();
        }
        else
        {
            nodeOwn.velocityAbscissae().boundaryFieldRef()[patchi_] = Zero;
        }

        // The outer side: the nodes of the patch, which the inversion of
        // its moments gave
        nodeNei.weight().boundaryFieldRef()[patchi_] = w;
        nodeNei.velocityAbscissae().boundaryFieldRef()[patchi_] = U;

        // The scalars of the outer side; those of the inner side are the
        // cells', which the advection scheme has set
        forAll(node.abscissae(), cmpt)
        {
            nodeNei.abscissae()[cmpt].boundaryFieldRef()[patchi_] =
                node.abscissae()[cmpt].boundaryField()[patchi_];
        }
    }
}


// ************************************************************************* //
