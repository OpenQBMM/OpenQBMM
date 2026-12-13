/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2026 Alberto Passalacqua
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
    Foam::momentGenerationModel

Description
    Abstract base class of the run-time selectable models that generate the
    moments of a distribution from the parameters given in a dictionary.

    A model computes the moments on the cells of the mesh, on a patch or on a
    set of cells, either directly or from the weights \f$ w_\alpha \f$ and
    the abscissae \f$ \xi_{\alpha,j} \f$ of the nodes of a quadrature it
    sets, as

    \f[
        M_{k_1 \ldots k_d} = \sum_\alpha w_\alpha \prod_{j=1}^{d}
        \xi_{\alpha,j}^{k_j}
    \f]

    The dimensions of the moments are built from the entries
    weightDimension and abscissaDimension (or abscissaDimension<j> for the
    component j) of the dictionary.

SourceFiles
    momentGenerationModel.C
    newMomentGenerationModel.C

\*---------------------------------------------------------------------------*/

#ifndef momentGeneration_H
#define momentGeneration_H

#include "fvMesh.H"
#include "volFields.H"
#include "dictionary.H"
#include "mappedLists.H"
#include "mappedPtrList.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class momentGenerationModel
{

    // Private member functions

        //- Disallow default bitwise copy construct
        momentGenerationModel(const momentGenerationModel&);

        //- Disallow default bitwise assignment
        void operator=(const momentGenerationModel&);


protected:

    // Protected data

        //- Reference to the mesh
        const fvMesh& mesh_;

        //- Reference to the dictionary of the phase
        const dictionary& dict_;

        //- Number of internal coordinates of the distribution
        const label nDimensions_;

        //- Number of nodes
        const label nNodes_;

        //- Number of moments
        const label nMoments_;

        //- Moment orders
        labelListList momentOrders_;

        //- Weights of the nodes
        mutable List<scalarField> weights_;

        //- Abscissae of the nodes, by node and component
        mutable List<List<scalarField>> abscissae_;

        //- Dimensions of the moments
        mappedPtrList<dimensionSet> momentDimensions_;

        //- Moments computed from the weights and abscissae
        mutable mappedList<scalarField> moments_;


    // Protected member functions

        //- Compute the moments from the weights and abscissae
        void updateMoments();

        //- Zero the weights, abscissae and moments, sized on the cells
        //  (patchi = -1) or on a patch; return the size
        label reset(const label patchi = -1);

        //- Zero the weights, abscissae and moments, sized on a set of cells;
        //  return the size
        label reset(const labelList& cells);


public:

    //- Runtime information
    TypeName("momentGenerationModel");

    //- Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        momentGenerationModel,
        dictionary,
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentOrders,
            const label nNodes
        ),
        (mesh, dict, phaseName, momentOrders, nNodes)
    );


    // Constructor

        //- Construct from dictionary and number of nodes
        momentGenerationModel
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentsOrders,
            const label nNodes
        );


    // Selector

        //- Select the model named by the keyword type of the dictionary
        static autoPtr<momentGenerationModel> New
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentsOrders,
            const label nNodes
        );


    //- Destructor
    virtual ~momentGenerationModel();


    // Member Functions

        // Access

            //- Return the dimensions of the moments
            const mappedPtrList<dimensionSet>& momentDims() const
            {
                return momentDimensions_;
            }

            //- Return the moments
            const mappedList<scalarField>& moments() const
            {
                return moments_;
            }

        // Edit

        //- Update the weights, abscissae and moments from a dictionary, on
        //  the cells (patchi = -1) or on a patch
        virtual void updateMoments
        (
            const dictionary& dict,
            const label patchi = -1
        ) = 0;

        //- Update the weights, abscissae and moments from a dictionary, on a
        //  set of cells
        virtual void updateMoments
        (
            const dictionary& dict,
            const labelList& cells
        ) = 0;

        //- Write the fields derived from the moments once they are set on
        //  the internal field, the patches and the regions; none by default
        virtual void writeDerivedFields
        (
            const mappedPtrList<volScalarField>& moments
        ) const
        {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
