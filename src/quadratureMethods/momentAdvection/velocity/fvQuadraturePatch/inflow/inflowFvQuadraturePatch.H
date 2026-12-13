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

Class
    Foam::inflowFvQuadraturePatch

Description
    A boundary through which a distribution given by the case enters, as
    from a sparger or an injector.

    The distribution that enters is given by the moments of the patch,
    which must fix their values there (fixedValue, uniformFixedValue, ...):
    the quadrature inverts them to nodes of the patch, weights, abscissae
    and velocities, as it does the moments of every face of the boundary.
    The kinetic scheme takes the flux of a face from the side each node
    flows from, and the patch sets the two sides:

    - the outer side carries the nodes of the patch: a node whose velocity
      points into the domain enters with its weight, its abscissae and its
      velocity, and one whose velocity points out of it does not enter;
    - the inner side carries the nodes of the cell next to the face, its
      scalar abscissae included. With outflow no, the default, nothing
      leaves: the inner velocities are zero, as a sparger takes no gas back
      and a node that reaches it stays in the cell next to it. With outflow
      yes, a node of the cell whose velocity points out of the domain
      leaves with it.

    The flux entering is fixed by the patch. A solver that corrects the
    fluxes of the nodes with its pressure leaves it alone, which a
    fixedFluxPressure condition on the patch expects.

Usage
    In the momentAdvection dictionary of the quadrature:
    \verbatim
    inlet
    {
        type        inflow;
        outflow     no;     // optional, no by default
    }
    \endverbatim

SourceFiles
    inflowFvQuadraturePatch.C

\*---------------------------------------------------------------------------*/

#ifndef inflowFvQuadraturePatch_H
#define inflowFvQuadraturePatch_H

#include "fvQuadraturePatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class inflowFvQuadraturePatch Declaration
\*---------------------------------------------------------------------------*/

class inflowFvQuadraturePatch
:
    public fvQuadraturePatch
{
    // Private data

        //- Whether a node of the cell next to the patch may leave through it
        const bool outflow_;


public:

    //- Runtime type information
    TypeName("inflow");


    // Constructors

        //- Construct from the patch, its dictionary, the quadrature and the
        //  nodes of the two sides of the faces
        inflowFvQuadraturePatch
        (
            const fvPatch& patch,
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            PtrList<surfaceVelocityNode>& nodesOwn,
            PtrList<surfaceVelocityNode>& nodesNei
        );


    //- Destructor
    virtual ~inflowFvQuadraturePatch();


    // Member Functions

        //- Set the nodes of the two sides of the faces of the patch
        virtual void update();

        //- The inner side of the faces carries the nodes of the cells
        virtual bool cellSide() const
        {
            return true;
        }

        //- A node of the cell leaves where the patch lets it
        virtual bool outflow() const
        {
            return outflow_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
