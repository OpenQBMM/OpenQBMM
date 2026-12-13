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

Class
    Foam::fvQuadraturePatch

Description
    Abstract class for the boundary conditions of the advection of a velocity
    moment set: on every face of its patch a condition sets the nodes of the
    two sides, from which the kinetic scheme takes the flux.

SourceFiles
    fvQuadraturePatch.C
    newFvQuadraturePatch.C

\*---------------------------------------------------------------------------*/

#ifndef fvQuadraturePatch_H
#define fvQuadraturePatch_H

#include "fvCFD.H"
#include "IOdictionary.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "quadratureNodes.H"
#include "momentFieldSets.H"
#include "quadratureApproximations.H"
#include "surfaceInterpolationScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class fvQuadraturePatch Declaration
\*---------------------------------------------------------------------------*/

class fvQuadraturePatch
{
    // Private member functions

        //- Disallow default bitwise copy construct
        fvQuadraturePatch(const fvQuadraturePatch&);

        //- Disallow default bitwise assignment
        void operator=(const fvQuadraturePatch&);


protected:

    // Protected data

        //- The patch
        const fvPatch& patch_;

        //- Patch index
        const label patchi_;

        //- The quadrature whose moments are advected
        const velocityQuadratureApproximation& quadrature_;

        //- Owner nodes
        PtrList<surfaceVelocityNode>& nodesOwn_;

        //- Neighbour nodes
        PtrList<surfaceVelocityNode>& nodesNei_;


    // Protected member functions

        //- Copy the weight of the cell next to each face of the patch onto
        //  both sides of that face, before a condition reflects, filters or
        //  rebalances; the scalar abscissae are those of the cells too,
        //  which the advection scheme gives the faces of a patch with
        //  cellSide()
        void copyWeightsFromCells();


public:

    //- Runtime type information
    TypeName("fvQuadraturePatch");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            fvQuadraturePatch,
            dictionary,
            (
                const fvPatch& patch,
                const dictionary& dict,
                const velocityQuadratureApproximation& quadrature,
                PtrList<surfaceVelocityNode>& nodesOwn,
                PtrList<surfaceVelocityNode>& nodesNei
            ),
            (patch, dict, quadrature, nodesOwn, nodesNei)
        );


    // Constructors

        //- Construct from velocityMomentSet
        fvQuadraturePatch
        (
            const fvPatch& patch,
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            PtrList<surfaceVelocityNode>& nodesOwn,
            PtrList<surfaceVelocityNode>& nodesNei
        );


    //- Destructor
    virtual ~fvQuadraturePatch();


    // Selectors

        //- Select the boundary condition the dictionary of the patch names
        static autoPtr<fvQuadraturePatch> New
        (
            const fvPatch& patch,
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            PtrList<surfaceVelocityNode>& nodesOwn,
            PtrList<surfaceVelocityNode>& nodesNei
        );


    // Member Functions

        //- Update boundary flux
        virtual void update() = 0;

        //- Whether the inner side of the faces of the patch carries the
        //  nodes of the cells next to them, whose scalar abscissae the
        //  advection scheme then gives the faces. Else the faces keep the
        //  nodes of the patch, the inversion of its moments
        virtual bool cellSide() const
        {
            return false;
        }

        //- Whether a node of the cell next to a face leaves through it
        virtual bool outflow() const
        {
            return true;
        }

        //- Whether a solver may correct the flux of a node through the
        //  patch, as its pressure corrects the flux through a face: yes
        //  where the nodes leave freely, no where the patch sets the flux
        virtual bool correctable() const
        {
            return false;
        }

        //- Whether a correction towards the inside of a correctable patch
        //  lets the phase in, the one of the cell next to the patch at its
        //  own fraction, or stops at a flux of zero
        virtual bool admitsInflow() const
        {
            return false;
        }

        //- Whether the nodes of the patch enter through its faces, on
        //  whose outer side they are. Else that side carries the nodes of
        //  the cells, returned by a wall or a plane of symmetry, or nothing
        virtual bool patchNodesEnter() const
        {
            return true;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
