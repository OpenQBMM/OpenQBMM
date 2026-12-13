/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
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
    Foam::quadratureNode

Description
    Quadrature node, which stores the fields of a quadrature weight and of
    the corresponding abscissae.

    A particle is a sphere. Its size abscissa x is its diameter d, its
    volume v = pi d^3/6 or its mass m = rho v, rho the density
    thermo:rho.\<distribution\>; a mass without it is taken as a volume. The
    weight is the number density n of the particles of the node or, where
    it is dimensionless, the volume fraction of the node, n v. The share of
    a particle in the moment of order k in the size is x^k for number
    densities and v x^k for volume fractions, written

    \f[
        s_k(x) = c \, x^{k + q},
    \f]

    with q = 0 and c = 1 for number densities; for volume fractions q = 3
    and c = pi/6 on a length, q = 1 and c = 1/rho on a mass, q = 1 and
    c = 1 on a volume. A source of a moment is the sum over the particles
    of the rate of change of their share of it; the weight of a node over
    x^q is n c, and a rate of the diameter is one of the abscissa through
    dx/dd: 1 on a length, pi d^2/2 on a volume, rho pi d^2/2 on a mass.

SourceFiles
    quadratureNode.C
    quadratureNodeI.H

\*---------------------------------------------------------------------------*/

#ifndef quadratureNode_H
#define quadratureNode_H

#include "fvMesh.H"
#include "PtrList.H"
#include "dictionary.H"
#include "dictionaryEntry.H"
#include "mappedList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class quadratureNode Declaration
\*---------------------------------------------------------------------------*/
template<class scalarType, class vectorType>
class quadratureNode
{
protected:

        //- Typedefs

        typedef scalarType weightType;
        typedef scalarType abscissaType;
        typedef PtrList<abscissaType> abscissaeType;
        typedef vectorType velocityAbscissaeType;


    // Protected data

        //- Name of the quadrature node
        word name_;

        //- Node weight
        weightType weight_;

        //- Node abscissae
        abscissaeType abscissae_;

        //- Indices of abscissa components
        labelList scalarIndexes_;

        //- Indices of velocity components
        labelList velocityIndexes_;

        //- Index of size component
        label sizeIndex_;

        //- Bool to indicate if abscissas are based on length
        bool lengthBased_;

        //- Bool to indicate if abscissas are based on mass
        bool massBased_;

        //- Pointer to density field
        const volScalarField* rhoPtr_;

        //- Bool to indicate if weights are volume fractions
        bool useVolumeFraction_;


public:

    // Constructors

        // Constructors

        //- Construct from name, mesh and dimensions
        quadratureNode
        (
            const word& name,
            const word& distributionName,
            const fvMesh& mesh,
            const dimensionSet& weightDimensions,
            const PtrList<dimensionSet>& abscissaeDimensions,
            const wordList& boundaryTypes
        );

        //- Construct from name, number of secondary nodes, mesh and dimensions
        quadratureNode
        (
            const word& name,
            const word& distributionName,
            const fvMesh& mesh,
            const dimensionSet& weightDimensions,
            const PtrList<dimensionSet>& abscissaeDimensions
        );

        //- Return clone
        autoPtr<quadratureNode<scalarType, vectorType>> clone() const;

        //- The name of a node from its indexes: node followed by the index in
        //  every dimension up to the last with more than one node, joined by
        //  underscores; node0 where every dimension carries one node
        static word nodeName
        (
            const labelList& indexes,
            const labelList& nNodes
        );

        //- Return a pointer to a new quadrature node created on freestore
        //  from Istream
        class iNew
        {
            //- Name of the distribution
            const word distributionName_;

            //- Mesh of the node fields
            const fvMesh& mesh_;

            //- Dimensions of the weight
            const dimensionSet& weightDimensions_;

            //- Dimensions of the abscissae
            const PtrList<dimensionSet>& abscissaeDimensions_;

            //- Boundary types of the node fields
            const wordList& boundaryTypes_;

            //- Number of nodes in every dimension, which names the nodes
            const labelList nNodes_;

        public:

            //- Construct from the arguments of the node constructor
            iNew
            (
                const word& distributionName,
                const fvMesh& mesh,
                const dimensionSet& weightDimensions,
                const PtrList<dimensionSet>& abscissaeDimensions,
                const wordList& boundaryTypes,
                const labelList& nNodes = labelList()
            )
            :
                distributionName_(distributionName),
                mesh_(mesh),
                weightDimensions_(weightDimensions),
                abscissaeDimensions_(abscissaeDimensions),
                boundaryTypes_(boundaryTypes),
                nNodes_(nNodes)
            {}

            //- A new node of the indexes read from the stream
            autoPtr<quadratureNode<scalarType, vectorType>>
            operator()(Istream& is) const
            {
                labelList ent(is);

                return operator()(ent);
            }

            //- A new node of the given indexes
            autoPtr<quadratureNode<scalarType, vectorType>>
            operator()(const labelList& ent) const
            {
                return autoPtr<quadratureNode<scalarType, vectorType>>
                (
                    new quadratureNode<scalarType, vectorType>
                    (
                        nodeName(ent, nNodes_),
                        distributionName_,
                        mesh_,
                        weightDimensions_,
                        abscissaeDimensions_,
                        boundaryTypes_
                    )
                );
            }
        };


    //- Destructor
    virtual ~quadratureNode();


    // Member Functions

        // Access

            //- Return the name of the node
            const word& name() const;

            //- Return abscissa indexes
            const labelList& scalarIndexes() const;

            //- Return velocity indexes
            const labelList& velocityIndexes() const;

            //- Return size index
            label sizeIndex() const;

            //- Return if the node length based or not
            bool lengthBased() const;

            //- Return if the weight is a volume fraction
            bool useVolumeFraction() const;

            //- Const access to the weight of the node
            const weightType& weight() const;

            //- Non-const access to the weight of the node
            weightType& weight();

            //- Const access to the scalar abscissa of the node
            const abscissaeType& abscissae() const;

            //- Non-const access to the scalar abscissa of the node
            abscissaeType& abscissae();

            //- Const access to the velocity abscissa of the node
            virtual const velocityAbscissaeType& velocityAbscissae() const;

            //- Non-const access to the velcity abscissa of the node
            virtual velocityAbscissaeType& velocityAbscissae();

            //- Take the density of a mass coordinate from the field given,
            //  which has to outlive the node, rather than from the thermo:
            //  the density of a node with a temperature of its own
            void setDensity(const volScalarField& rho)
            {
                rhoPtr_ = &rho;
            }

            //- Whether the node has a density, that of a mass coordinate
            bool hasDensity() const
            {
                return rhoPtr_ != nullptr;
            }

            //- The density of the node in a cell, that of its mass
            //  coordinate: the field given to setDensity or read from the
            //  thermo of the distribution (hasDensity)
            scalar rho(const label celli) const
            {
                return (*rhoPtr_)[celli];
            }

            //- Return the diameter of the sphere of the given size abscissa
            tmp<volScalarField> d(const volScalarField& abscissa) const;

            //- Return the diameter of the sphere of the given size abscissa
            //  in a cell
            scalar d(const label celli, const scalar& abscissa) const;

            //- Return the volume of a particle of the given size abscissa:
            //  pi d^3/6, m/rho, or the abscissa of a volume
            tmp<volScalarField> particleVolume
            (
                const volScalarField& abscissa
            ) const;

            //- Return the volume of a particle of the given size abscissa in
            //  a cell
            scalar particleVolume
            (
                const label celli,
                const scalar& abscissa
            ) const;

            //- Return the number density field given a node weight and
            //  abscissa: the weight, or the weight over the particle volume
            //  for volume fractions
            tmp<volScalarField> numberDensity
            (
                const volScalarField& weight,
                const volScalarField& abscissa
            ) const;

            //- Return the number density in a cell given a node weight and
            //  abscissa
            scalar numberDensity
            (
                const label celli,
                const scalar& weight,
                const scalar& abscissa
            ) const;

            //- Return the order q of the share c x^(k + q) of a particle in
            //  the moment of order k in the size
            label shareOrder() const;

            //- Return the coefficient c of the share c x^(k + q) of a
            //  particle in the moment of order k in the size, in a cell
            scalar shareCoefficient(const label celli) const;

            //- Return x^q of the given size abscissa, bounded below by
            //  SMALL^3 for volume fractions: the weight over it is n c
            scalar shareSize(const scalar& abscissa) const;

            //- Return the derivative of the size abscissa with respect to the
            //  diameter of a particle of diameter d, in a cell
            scalar dAbscissaDd(const label celli, const scalar& d) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#ifdef NoRepository
#   include "quadratureNodeI.H"
#   include "quadratureNode.C"
#endif
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
