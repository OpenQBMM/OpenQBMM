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
    Foam::velocityAdvection::VikasQuasiSecondOrder

Description
    Quasi-second-order velocity moment advection with a kinetic scheme: the
    weights are reconstructed with a Minmod limiter, the velocities upwind.
    In a cell next to the boundary the slope of a weight is taken against
    the node of the patch where the nodes of the patch enter through the
    faces (patchNodesEnter()), and is nil towards any other patch and a
    wedge, whose faces return the nodes of the cell or carry nothing.

SourceFiles
    VikasQuasiSecondOrderVelocityAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef VikasQuasiSecondOrderVelocityAdvection_H
#define VikasQuasiSecondOrderVelocityAdvection_H

#include "firstOrderKineticVelocityAdvection.H"
#include "supportType.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace velocityAdvection
{

/*---------------------------------------------------------------------------*\
                    Class VikasQuasiSecondOrder Declaration
\*---------------------------------------------------------------------------*/

class VikasQuasiSecondOrder
:
    public firstOrderKinetic
{
    // Private data

        //- Weight below which a node is left out of the Courant limit
        scalar minWeight_;

        //- How many times a node left out would have lowered the limit;
        //  counted by a const member, hence mutable
        mutable label nDroppedNodes_;

        //- The lowest limit a node left out would have set
        mutable scalar lowestDroppedLimit_;

        //- Whether the nodes left out were reported
        mutable bool warnedDroppedNodes_;


public:

    //- Runtime type information
    TypeName("Vikas");


    // Constructors

        //- Construct from velocityMomentSet
        VikasQuasiSecondOrder
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const List<supportType>& supports
        );


    //- Destructor
    virtual ~VikasQuasiSecondOrder();


    // Public member functions

        //- Return the maximum Courant number ensuring moment
        //  realizability: realizableDeltaTFactor() up to one
        virtual scalar realizableCo() const;

        //- The factor on the present step at which the weight of a node
        //  the fastest cell loses over the step reaches its own
        virtual scalar realizableDeltaTFactor() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace velocityAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
