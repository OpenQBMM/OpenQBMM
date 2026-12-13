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
    Foam::outflowFvQuadraturePatch

Description
    A boundary the nodes leave through with their own velocity, and none
    enters through. The flux through it may be corrected by the pressure
    of a solver, as the flux through a face inside the domain: the patch
    is a given pressure, and the nodes answer it there as anywhere, but
    a correction towards the inside stops at a flux of zero, so that
    nothing enters.

    With \c inflow \c yes the correction is kept where it points inside,
    and the phase of the cell next to the patch enters through it, at its
    own fraction, at rest, with the moments of that cell: the top of a
    headspace above a liquid breathes with the surface below it, the gas
    leaving as the surface rises and coming back as it falls. Without it
    the pressure of a solver, asking for the volume the gas will not bring
    in, draws the liquid in through the top instead.

Usage
    In the momentAdvection dictionary of the quadrature:
    \verbatim
    outlet
    {
        type    outflow;
        inflow  yes;    // optional, no by default
    }
    \endverbatim

SourceFiles
    outflowFvQuadraturePatch.C

\*---------------------------------------------------------------------------*/

#ifndef outflowFvQuadraturePatch_H
#define outflowFvQuadraturePatch_H

#include "fvQuadraturePatch.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class outflowFvQuadraturePatch Declaration
\*---------------------------------------------------------------------------*/

class outflowFvQuadraturePatch
:
    public fvQuadraturePatch
{
    // Private data

        //- Whether the phase of the cells next to the patch enters through
        //  it where the correction of a solver points inside
        Switch inflow_;


public:

    //- Runtime type information
    TypeName("outflow");


    // Constructors

        //- Construct from velocityMomentSet
        outflowFvQuadraturePatch
        (
            const fvPatch& patch,
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            PtrList<surfaceVelocityNode>& nodesOwn,
            PtrList<surfaceVelocityNode>& nodesNei
        );


    //- Destructor
    virtual ~outflowFvQuadraturePatch();

    // Member Functions

        //- Update boundary flux
        virtual void update();

        //- The inner side of the faces carries the nodes of the cells
        virtual bool cellSide() const
        {
            return true;
        }

        //- No node of the patch enters through its faces
        virtual bool patchNodesEnter() const
        {
            return false;
        }

        //- The pressure of a solver may correct the flux through the patch
        virtual bool correctable() const
        {
            return true;
        }

        //- Whether a correction towards the inside lets the phase in
        virtual bool admitsInflow() const
        {
            return inflow_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
