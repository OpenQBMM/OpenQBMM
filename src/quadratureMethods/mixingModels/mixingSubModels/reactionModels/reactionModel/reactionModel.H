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
    Foam::mixingSubModels::reactionModel

Description
    Base class of the reaction of the compositions conditioned on the
    mixture fraction, one environment at a time.

    An environment is a node of the quadrature of conditional means: a
    weight \f$w_i\f$, a mixture fraction \f$\xi_i\f$ and a composition
    \f$Y_i\f$. A reaction changes the composition of an environment and
    neither its weight nor its mixture fraction, so that the source of the
    moment of order k in the mixture fraction and one in the composition j
    is
    \f[
        \frac{d \langle \xi^k Y_j \rangle}{dt}
      = \sum_i w_i \xi_i^k \, \dot\omega_j(Y_i, T_i, p),
    \f]
    with \f$\dot\omega_j\f$ the rate of the composition j, which the
    quadrature gives without closure. A reaction model advances the
    composition of every environment over the time step and rebuilds the
    moments from the nodes, which integrates these equations exactly. The
    reaction is a step after the mixing of the moments, a first-order
    splitting.

    The concrete model defines the compositions, how many the quadrature
    carries, the temperature of an environment, and what it does with the
    mean composition of a cell once the environments have reacted.

Usage
    Selected in the reaction sub-dictionary of the mixing model by
    reactionModel, none when the sub-dictionary is missing:
    \verbatim
    reaction
    {
        reactionModel   chemistry;   // none | chemistry
        ...                          // entries of the model
    }
    \endverbatim

SourceFiles
    reactionModel.C
    newReactionModel.C

\*---------------------------------------------------------------------------*/

#ifndef reactionModel_H
#define reactionModel_H

#include "dictionary.H"
#include "fvMesh.H"
#include "runTimeSelectionTables.H"
#include "quadratureApproximations.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace mixingSubModels
{

/*---------------------------------------------------------------------------*\
                       Class reactionModel Declaration
\*---------------------------------------------------------------------------*/

class reactionModel
{
    // Private member functions

        //- No copy construct
        reactionModel(const reactionModel&) = delete;

        //- No copy assignment
        void operator=(const reactionModel&) = delete;


protected:

    // Protected data

        //- Dictionary of the model
        const dictionary dict_;

        //- Mesh
        const fvMesh& mesh_;

        //- The quadrature whose nodes are the environments
        const velocityQuadratureApproximation& quadrature_;

        //- Number of compositions conditioned on the mixture fraction
        const label nCompositions_;


public:

    //- Runtime type information
    TypeName("reactionModel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        reactionModel,
        dictionary,
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const label nCompositions
        ),
        (dict, quadrature, nCompositions)
    );


    // Constructors

        //- Construct from the dictionary of the reaction, the quadrature
        //  whose nodes are the environments and the number of compositions
        //  it carries
        reactionModel
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const label nCompositions
        );


    // Selectors

        //- Select the model named by reactionModel in the dictionary, none
        //  when the dictionary has no such entry
        static autoPtr<reactionModel> New
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const label nCompositions
        );


    //- Destructor
    virtual ~reactionModel();


    // Member Functions

        //- Number of compositions conditioned on the mixture fraction
        inline label nCompositions() const
        {
            return nCompositions_;
        }

        //- Whether the model changes the compositions
        virtual bool reacts() const = 0;

        //- Whether the model itself brings back the compositions of a node
        //  outside their bounds, in which case the inversion does not clip
        //  them
        virtual bool projects() const
        {
            return false;
        }

        //- Advance the compositions of every environment of every cell
        //  over the time step of the case, and rebuild the moments from
        //  the nodes
        virtual void react(velocityQuadratureApproximation& quadrature) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace mixingSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
