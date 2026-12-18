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
    Foam::fieldMomentInversion

Description
    Abstract class for run-time selection of field moment inversion.

SourceFiles
    fieldMomentInversion.C

\*---------------------------------------------------------------------------*/

#ifndef fieldMomentInversion_H
#define fieldMomentInversion_H

#include "runTimeSelectionTables.H"
#include "quadratureNodes.H"
#include "multivariateMomentSet.H"
#include "univariateMomentSet.H"
#include "momentFieldSets.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class fieldMomentInversion Declaration
\*---------------------------------------------------------------------------*/

class fieldMomentInversion
{
protected:

    // Protected data

        //- Const refrence to the mesh
        const fvMesh& mesh_;

        //- Moment orders, to map the moments
        const labelListList& momentOrders_;

        //- Node indexes, to map the nodes
        const labelListList& nodeIndexes_;

        //- Whether the population of the domain has been reported as close
        //  to the threshold a cell is taken as empty at
        mutable bool warnedSmallM0_;


    // Protected member functions

        //- Warn, once, when the largest zero-order moment the field reaches
        //  is close enough to smallM0 that cells holding a real part of the
        //  population would be taken as empty
        void checkSmallM0(const volScalarField& m0) const;


public:

    //- Runtime type information
    TypeName("fieldMomentInversion");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            fieldMomentInversion,
            dictionary,
            (
                const dictionary& dict,
                const fvMesh& mesh,
                const labelListList& momentOrders,
                const labelListList& nodeIndexes,
                const labelList& velocityIndexes
            ),
            (
                dict,
                mesh,
                momentOrders,
                nodeIndexes,
                velocityIndexes
            )
        );


    // Constructors

        //- Construct from univariateMomentSet
        fieldMomentInversion
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const labelListList& nodeIndexes,
            const labelList& velocityIndexes
        );

        //- Disallow default bitwise copy construct
        fieldMomentInversion(const fieldMomentInversion&) = delete;


    //- Destructor
    virtual ~fieldMomentInversion();


    // Selectors

        //- The type of field inversion a quadrature dictionary selects; the
        //  legacy name basicVelocityFieldMomentInversion is read as
        //  basicMultivariateFieldMomentInversion, with a warning
        static word fieldInversionType(const dictionary& dict);

        //- The dictionary of the inversion of a quadrature of several
        //  dimensions, basicMultivariateMomentInversion, or under its legacy
        //  name basicVelocityMomentInversion, with a warning
        static const dictionary& multivariateInversionDict
        (
            const dictionary& dict
        );

        //- The orders of the moments a case carries and the indexes of its
        //  nodes, built by the inversion the quadrature dictionary selects
        //  from its counts, or as the case lists them
        static void momentSet
        (
            const dictionary& dict,
            labelListList& momentOrders,
            labelListList& nodeIndexes
        );

        //- The support of each of the nDimensions dimensions: a size on R+
        //  and the velocities on R for a velocity quadrature, those of the
        //  model for a univariate one and for conditional means, and those
        //  its dictionary lists for conditionalGQMOM
        static List<supportType> momentSupports
        (
            const dictionary& dict,
            const label nDimensions,
            const List<supportType>& modelSupports
        );

        //- The moments and the nodes the inversion the dictionary selects
        //  builds, and whether it builds them at all
        static bool buildMomentSet
        (
            const dictionary& dict,
            const word& fieldInversion,
            labelListList& momentOrders,
            labelListList& nodeIndexes
        );

        //- Select the field inversion the quadrature dictionary names
        static autoPtr<fieldMomentInversion> New
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const labelListList& nodeIndexes,
            const labelList& velocityIndexes
        );


    // Public member Functions

        // Scalar moment inversions

            //- Invert moments in the entire computational domain
            virtual void invert
            (
                const volScalarMomentFieldSet& moments,
                mappedPtrList<volScalarNode>& nodes
            ) = 0;

            //- Invert moments on boundaries
            virtual void invertBoundaryMoments
            (
                const volScalarMomentFieldSet& moments,
                mappedPtrList<volScalarNode>& nodes
            ) = 0;

            //- Invert moments in a single cell
            virtual bool invertLocalMoments
            (
                const volScalarMomentFieldSet& moments,
                mappedPtrList<volScalarNode>& nodes,
                const label celli,
                const bool fatalErrorOnFailedRealizabilityTest = true
            ) = 0;


        // Velocity moment inversions

            //- Invert moments in the entire computational domain
            virtual void invert
            (
                const volVelocityMomentFieldSet& moments,
                mappedPtrList<volVelocityNode>& nodes
            ) = 0;

            //- Invert moments on boundaries
            virtual void invertBoundaryMoments
            (
                const volVelocityMomentFieldSet& moments,
                mappedPtrList<volVelocityNode>& nodes
            ) = 0;

            //- Invert moments in a single cell
            virtual bool invertLocalMoments
            (
                const volVelocityMomentFieldSet& moments,
                mappedPtrList<volVelocityNode>& nodes,
                const label celli,
                const bool fatalErrorOnFailedRealizabilityTest = true
            ) = 0;

        //- Whether the inversion keeps a conditioned value within its
        //  support, where it has such a thing to do
        virtual void clipToSupports(const bool clip)
        {}

        //- Return the smallest accepted value for m0
        virtual scalar smallM0() const = 0;

        //- Return the smallest accepted value for m0
        virtual scalar smallZeta() const = 0;

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const fieldMomentInversion&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
