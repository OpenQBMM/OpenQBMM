/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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
    Foam::univariateAdvection::firstOrderKinetic

Description
    First-order kinetic transport of the moments of a distribution of one
    scalar coordinate or more. The moments of a cell are inverted into nodes,
    and the nodes are interpolated upwind on the two sides of every face; the
    flux of a moment through a face is the moment of the owner side times the
    outflow of the flux phi and the one of the neighbour side times its
    inflow, so that the moments of a cell stay realizable up to a Courant
    number of one where phi is divergence-free.

    The moments of one coordinate are inverted into as many nodes as they
    determine, with the basicMomentInversion of the dictionary of the scheme.
    Those of more than one are inverted into all the nodes of the quadrature,
    with the basicMultivariateMomentInversion of the dictionary of the scheme
    or, where it has none, with that of the quadrature. The Courant number
    of one holds where the quadrature reproduces every transported moment.

SourceFiles
    firstOrderKineticUnivariateAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef firstOrderKineticUnivariateAdvection_H
#define firstOrderKineticUnivariateAdvection_H

#include "univariateMomentAdvection.H"
#include "fieldMomentInversion.H"
#include "supportType.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace univariateAdvection
{

/*---------------------------------------------------------------------------*\
                    Class firstOrderKinetic Declaration
\*---------------------------------------------------------------------------*/

class firstOrderKinetic
:
    public univariateMomentAdvection
{
    // Private data

        //- List of quadrature nodes used for moment advection
        autoPtr<mappedPtrList<volScalarNode>> nodes_;

        //- List of interpolated nodes (neighbour)
        autoPtr<mappedPtrList<surfaceScalarNode>> nodesNei_;

        //- List of interpolated nodes (owner)
        autoPtr<mappedPtrList<surfaceScalarNode>> nodesOwn_;

        //- List of interpolated moments (neighbour)
        surfaceScalarMomentFieldSet momentsNei_;

        //- List of interpolated moments (owner)
        surfaceScalarMomentFieldSet momentsOwn_;

        //- Flux moment inversion method
        autoPtr<fieldMomentInversion> momentFieldInverter_;

        //- Number of nodes used for advection
        label nNodes_;


protected:

        //- Protected member functions
        void interpolateNodes();


public:

    //- Runtime type information
    TypeName("firstOrderKinetic");


    // Constructors

        //- Construct from univariateMomentSet
        firstOrderKinetic
        (
            const dictionary& dict,
            const scalarQuadratureApproximation& quadrature,
            const surfaceScalarField& phi,
            const supportType& support
        );


    //- Destructor
    virtual ~firstOrderKinetic();


    // Public member functions

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const;

        //- Update moment advection
        virtual void update();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace univariateAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
