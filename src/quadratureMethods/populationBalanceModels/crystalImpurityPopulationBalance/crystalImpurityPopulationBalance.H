/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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
    Foam::PDFTransportModels::populationBalanceModels::
    crystalImpurityPopulationBalance

Description
    Population balance of crystals that grow from a solution with impurities
    and incorporate them.

    The population is a distribution of the length L of the crystals and of
    the ratio r_j of the mass of each impurity they hold to their own
    (crystalImpurity). The size is treated as in the univariate population
    balance (univariatePopulationBalance), with which this one shares the
    transport, the integration of the sources and the exchange of mass with
    the solute, here required. Every impurity j

    - reduces the rate of growth of the crystals by its growth factor f_j,
      the reductions of several impurities adding up as those of the sites
      each of them covers (Borsos et al., 2016, equation 7),

      \f[
          G = G_0 \max\left[ 1 - \sum_j (1 - f_j), 0 \right]
          \quad \mathrm{for} \quad G_0 > 0,
      \f]

    - is taken by the layer that grows, and returned by the crystals that
      dissolve.

    The sources of the moment \f$m_{p,k} = \langle L^p \prod_j r_j^{k_j}
    \rangle\f$ are

    \f[
        S_G = \left\langle p L^{p - 1} G \prod_j r_j^{k_j}
            + L^p \sum_j k_j r_j^{k_j - 1} \frac{d r_j}{d t}
              \prod_{l \neq j} r_l^{k_l} \right\rangle,
    \f]

    \f[
        S_J = J L_0^p \prod_j r_{0, j}^{k_j},
    \f]

    for growth and nucleation. Two crystals that aggregate make one of the
    volume and the impurities of the two, whose ratio is the mean of theirs
    over their volumes, and the fragments of one that breaks keep its ratio,

    \f[
        S_A = \frac{1}{2} \sum_{\alpha, \beta} n_\alpha n_\beta K_a \left[
                L_{\alpha \beta}^p \prod_j r_{\alpha \beta, j}^{k_j}
              - L_\alpha^p \prod_j r_{\alpha, j}^{k_j}
              - L_\beta^p \prod_j r_{\beta, j}^{k_j}
            \right],
        \quad
        L_{\alpha \beta}^3 = L_\alpha^3 + L_\beta^3,
        \quad
        r_{\alpha \beta} =
            \frac{L_\alpha^3 r_\alpha + L_\beta^3 r_\beta}
            {L_\alpha^3 + L_\beta^3},
    \f]

    \f[
        S_B = \sum_\alpha n_\alpha K_b \prod_j r_{\alpha, j}^{k_j}
            \left[ \bar{b}_p(L_\alpha) - L_\alpha^p \right].
    \f]

    They hold for moments of any order, so that the inversion of the case
    decides how the impurities are described.

    - With conditionalMeans every size has the mean ratio of its crystals.
      The moments of a ratio are best those of orders 3 to N + 2 in the
      length, N being the number of nodes: the first is the mass of the
      impurity, and the sources of growth, nucleation and dissolution are
      closed on them.
    - With conditional, every size has the distribution of the ratio. The
      moments of the ratio start at the order zero in the length, and reach
      the third with four nodes in the length or more. The mass of the
      impurity stays exact; with nucleation the other moments of the ratio
      are approximated by the quadrature.

    No rate depends on the impurity a crystal holds: the mean is enough for
    the size, the solute and the impurities in the solution, and the
    distribution adds the spread among the crystals. For the same reason the
    ratio is not bounded: the mean of a node of few crystals can be below
    zero by the error of the quadrature, and bounding it would change the
    moments.

    Reference
    \verbatim
        "Multi-impurity adsorption model for modeling crystal purity and shape
        evolution during crystallization processes in impure media"
        A Borsos, A Majumder, Z K Nagy
        Crystal Growth & Design
        Volume 16, Pages 555-568, 2016
    \endverbatim

Usage
    The entries of the univariate population balance, in the dictionary
    crystalImpurityCoeffs, and one dictionary for every impurity, in the
    order of their coordinates,

    \verbatim
    impurities
    {
        aluminium
        {
            field           Ci;
            nucleusRatio    0;

            impurityIncorporationModel MaedaMajumderBorsos;
            ...
        }
    }
    \endverbatim

    with the moments of the quadrature in the orders of L, r_1, r_2, ... and
    the moment <L^3 r_j> of every impurity in the set.

SourceFiles
    crystalImpurityPopulationBalance.C

\*---------------------------------------------------------------------------*/

#ifndef crystalImpurityPopulationBalance_H
#define crystalImpurityPopulationBalance_H

#include "univariatePopulationBalance.H"
#include "crystalImpurity.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

/*---------------------------------------------------------------------------*\
              Class crystalImpurityPopulationBalance Declaration
\*---------------------------------------------------------------------------*/

class crystalImpurityPopulationBalance
:
    public univariatePopulationBalance
{
    // Private data

        //- The impurities, in the order of their coordinates
        PtrList<populationBalanceSubModels::crystalImpurity> impurities_;

        //- Orders of the moment <L^3 r> of every impurity, its mass
        List<labelList> massOrders_;

        //- Growth factor of the cell the sources are evaluated in
        scalar growthFactor_;


    // Private Member Functions

        //- Product of the ratios of the impurities raised to the orders of a
        //  moment
        inline scalar product
        (
            const labelList& momentOrder,
            const scalarList& r
        ) const;

        //- Length, number density and ratios of a node in a cell
        void readNode
        (
            const volScalarNode& node,
            const label celli,
            scalar& L,
            scalar& n,
            scalarList& r
        ) const;

        //- Source of growth and dissolution
        scalar growthSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature
        ) const;

        //- Source of nucleation
        scalar nucleationSource
        (
            const labelList& momentOrder,
            const label celli,
            const label environment
        ) const;

        //- Source of aggregation
        scalar aggregationSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature,
            const label environment
        ) const;

        //- Source of breakup
        scalar breakupSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature
        ) const;

        //- Rate of growth of a crystal of length L in a cell, slowed down by
        //  the impurities
        virtual scalar growthRate(const scalar L, const label celli) const;

        //- Start the exchange with the solution from the moments transported
        virtual void startMomentSources();

        //- Set the solution of a cell to that of its moments
        virtual void updateCellMomentSource(const label celli);

        //- Calculate source term for moment equation in the specified cell
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature,
            const label environment
        );


public:

    //- Runtime type information
    TypeName("crystalImpurity");


    // Constructors

        //- Construct from components
        crystalImpurityPopulationBalance
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    //- Destructor
    virtual ~crystalImpurityPopulationBalance() = default;


    // Member Functions

        //- Solve population balance equation
        virtual void solve();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceModels
} // End namespace PDFTransportModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
