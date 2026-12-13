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
    Foam::populationBalanceSubModels::breakupKernel

Description
    Abstract class of the breakup kernels. A kernel gives the breakup
    frequency of a particle, and the daughter distribution of the kernel
    the moments of the fragments it breaks into, both for a node of the
    quadrature from its size abscissa, its diameter and its cell. The
    source of the moment of order k in the size is

    \f[
        S = \sum_i \frac{w_i}{x_i^q} K_b(x_i, d_i)
            \left[ \bar{b}_{k + q}(x_i) - x_i^{k + q} \right],
    \f]

    the number density times the change of the share c x^(k + q) of the
    particles in the moment (quadratureNode): w/x^q is n c, the weight
    over x^q, and q is zero for number densities, three for volume
    fractions on a length and one on a volume or a mass.

SourceFiles
    breakupKernel.C

\*---------------------------------------------------------------------------*/

#ifndef breakupKernel_H
#define breakupKernel_H

#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"
#include "daughterDistribution.H"
#include "quadratureApproximations.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                    Class breakupKernel Declaration
\*---------------------------------------------------------------------------*/

class breakupKernel
{
protected:

    // Protected data

        //- Dictionary
        const dictionary& dict_;

        //- Mesh
        const fvMesh& mesh_;

        //- Coefficient of breakup kernel
        const dimensionedScalar Cb_;

        //- Daughter distribution function
        autoPtr
        <
            Foam::populationBalanceSubModels::daughterDistribution
        > daughterDistribution_;


public:

    //- Runtime type information
    TypeName("breakupKernel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        breakupKernel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh
        ),
        (dict, mesh)
    );


    // Constructors

        //- Construct from components
        breakupKernel
        (
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- Disallow default bitwise copy construct
        breakupKernel(const breakupKernel&) = delete;


    // Selectors

        //- Select the breakup kernel of the dictionary
        static autoPtr<breakupKernel> New
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~breakupKernel();


    // Member Functions

        //- Update the fields the kernel and its daughter distribution
        //  read, once per time step before the sources are computed
        virtual void preUpdate()
        {
            daughterDistribution_->preUpdate();
        }

        //- Breakup frequency of a particle of the given abscissa [1/s]
        virtual scalar Kb
        (
            const scalar& abscissa,
            const label celli,
            const label environment = 0
        ) const = 0;

        //- Breakup frequency of a node from its size abscissa, diameter and
        //  density (zero where it has none) [1/s]; Kb of the abscissa unless
        //  a kernel on the diameter overrides it
        virtual scalar nodeKb
        (
            const scalar& abscissa,
            const scalar& d,
            const scalar& rho,
            const label celli,
            const label environment = 0
        ) const
        {
            return Kb(abscissa, celli, environment);
        }

        //- Length based breakup source of a moment of a parent of the given
        //  abscissa and diameter in a cell, per breakup
        scalar nodeSource
        (
            const scalar& abscissa,
            const scalar& d,
            const label celli,
            const label momentOrder
        ) const;

        //- Mass based breakup source of a moment of a parent of the given
        //  abscissa and diameter in a cell, per breakup
        scalar massNodeSource
        (
            const scalar& abscissa,
            const scalar& d,
            const label celli,
            const label momentOrder
        ) const;

        //- Breakup source of a moment of a scalar quadrature
        scalar breakupSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature
        );

        //- Breakup source of a moment of a quadrature with velocities
        scalar breakupSource
        (
            const labelList& momentOrder,
            const label celli,
            const velocityQuadratureApproximation& quadrature
        );


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const breakupKernel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
