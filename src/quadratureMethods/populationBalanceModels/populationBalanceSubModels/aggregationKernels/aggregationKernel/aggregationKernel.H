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
    Foam::populationBalanceSubModels::aggregationKernel

Description
    Abstract class of the aggregation kernels, and the aggregation source of
    the moments they give.

    A pair of nodes i, j aggregates at the rate
    \f$r_{ij} = n_i n_j K_a(d_i, d_j, U_i - U_j)\f$, with n the number
    density, d the diameter of the sphere of the size abscissa
    (quadratureNode) and the relative velocity zero for a kernel of the
    size alone. The particle a pair makes has the mass of the two,
    \f$m_i + m_j\f$, and of every other coordinate, the scalars conditioned
    on the size and the velocity, the mean of the two weighted by their
    masses,
    \f[
        \phi_{ij} = \frac{m_i \phi_i + m_j \phi_j}{m_i + m_j},
    \f]
    the mass being the size abscissa, or its cube for a length, the
    particles sharing a density. The source of the moment of order k in the
    size x and l in the other coordinates is
    \f[
        S = c \left[ \sum_{i \le j} \frac{r_{ij} + r_{ji}}{2 (1 + \delta_{ij})}
            x_{ij}^{k + q} \phi_{ij}^l
          - \sum_i \sum_j r_{ij} x_i^{k + q} \phi_i^l \right],
    \f]
    c x^(k + q) the share of a particle in the moment (quadratureNode): x^k
    for number densities, v x^k for volume fractions, v the volume of the
    particle, pi d^3/6 on a length and m/rho on a mass. Coalescence so
    conserves the mass, the momentum and every scalar per unit mass, an
    enthalpy or a mass fraction. It is perfectly inelastic: the kinetic
    energy of the relative motion of the two is lost, and the velocity
    variance of the population decays where nothing sustains it.

    A scalar quadrature carries the size alone: its source is that of the
    moments of the size, and a moment with an order in another scalar is
    refused.

    A node of zero size, whatever its weight, holds no particles that
    collide and takes part in no pair under any kernel; nor does a node of
    no number density. The kernel is so evaluated on particles of positive
    size alone, and one singular at zero size, as the Brownian kernel, needs
    no bound on it.

SourceFiles
    aggregationKernel.C

\*---------------------------------------------------------------------------*/

#ifndef aggregationKernel_H
#define aggregationKernel_H

#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"
#include "quadratureApproximations.H"
#include <functional>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                    Class aggregationKernel Declaration
\*---------------------------------------------------------------------------*/

class aggregationKernel
{
protected:

    // Protected data

        //- Dictionary
        const dictionary& dict_;

        //- Mesh
        const fvMesh& mesh_;

        //- Coefficient of aggregation kernel
        const dimensionedScalar Ca_;


    // Protected functions

        //- Return true if the kernel depends on the sizes alone
        virtual bool pureSize() const
        {
            return true;
        }

        //- Length based aggregation source given two abscissae and an order
        scalar nodeSource
        (
            const scalar& abscissa1,
            const scalar& abscissa2,
            const label momentOrder
        ) const;

        //- Mass based aggregation source given two abscissae and an order
        scalar massNodeSource
        (
            const scalar& abscissa1,
            const scalar& abscissa2,
            const label momentOrder
        ) const;


public:

    //- The rate of growth of a particle of a given diameter in a cell [m/s]
    typedef std::function<scalar(const scalar, const label)>
        growthRateFunction;

    //- Runtime type information
    TypeName("aggregationKernel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        aggregationKernel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh
        ),
        (dict, mesh)
    );


    // Constructors

        //- Construct from components
        aggregationKernel
        (
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- Disallow default bitwise copy construct
        aggregationKernel(const aggregationKernel&) = delete;


    // Selectors

        //- Select the aggregation kernel of the dictionary
        static autoPtr<aggregationKernel> New
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~aggregationKernel();


    // Member Functions

        //- Take the rate of growth of the particles of the population
        //  balance, for the kernels that depend on it; nothing by default
        virtual void setGrowthRate(const growthRateFunction&)
        {}

        //- Update the fields the kernel reads, once per time step before
        //  the sources are computed
        virtual void preUpdate()
        {
            return;
        }

        //- Aggregation kernel of two particles [m3/s]
        virtual scalar Ka
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli,
            const label environment = 0
        ) const = 0;

        //- Aggregation source of a moment of the size of a scalar
        //  quadrature
        scalar aggregationSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature,
            const label environment
        );

        //- Aggregation source of a moment of a quadrature with
        //  velocities, which conserves the mass, the momentum and the
        //  scalars per unit mass
        scalar aggregationSource
        (
            const labelList& momentOrder,
            const label celli,
            const velocityQuadratureApproximation& quadrature,
            const label environment
        );


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const aggregationKernel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
