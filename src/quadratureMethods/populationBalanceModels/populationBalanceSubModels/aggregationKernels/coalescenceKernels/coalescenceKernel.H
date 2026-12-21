/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2017-2018 by Alberto Passalacqua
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
    Foam::populationBalanceSubModels::aggregationKernels::coalescence

Description
    Coalescence kernel of bubbles and drops, and aggregation kernel of
    crystals: the product of a collision frequency and an efficiency,
    selected by frequency and efficiency:
    \f[
        K_a = C_a \, \omega(d_i, d_j, U_r) \, P_c(d_i, d_j, U_r)
    \f]
    with \f$C_a\f$ the coefficient of the aggregation kernel and
    \f$U_r\f$ the relative velocity of the two nodes. The frequency and the
    efficiency read the thermo and the turbulence model of continuousPhase,
    an entry a flow of one phase leaves out.

    Each of the two reads its coefficients from the dictionary of the
    kernel with its own sub-dictionary, frequencyCoeffs or efficiencyCoeffs,
    laid over it. C1, a coefficient of different meaning in several
    frequencies and efficiencies, is given in the sub-dictionary of its
    model; a C1 of the dictionary of the kernel is read, with a warning, by
    each model whose sub-dictionary has none.

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        dispersedPhase      air;
        frequency           PrinceBlanch;
        efficiency          LuoFilmDrainage;
        sigma               0.07;

        frequencyCoeffs
        {
            C1              0.356;
        }

        efficiencyCoeffs
        {
            C1              1;
        }
    }
    \endverbatim

SourceFiles
    coalescenceKernel.C

\*---------------------------------------------------------------------------*/

#ifndef coalescenceKernel_H
#define coalescenceKernel_H

#include "aggregationKernel.H"
#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "turbulentFluidThermoModel.H"
#include "coalescenceFrequencyKernel.H"
#include "coalescenceEfficiencyKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
                    Class coalescenceKernel Declaration
\*---------------------------------------------------------------------------*/

class coalescence
:
    public aggregationKernel
{
    // Private data

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Dictionary of the frequency, frequencyCoeffs over that of the
        //  kernel
        const dictionary frequencyDict_;

        //- Dictionary of the efficiency, efficiencyCoeffs over that of the
        //  kernel
        const dictionary efficiencyDict_;

        //- Coalescence frequency model
        autoPtr<coalescenceFrequencyKernel> frequency_;

        //- Coalescence efficiency model
        autoPtr<coalescenceEfficiencyKernel> efficiency_;


    // Private Member Functions

        //- The dictionary of the kernel with its sub-dictionary coeffsName,
        //  where present, laid over it
        static dictionary modelDict
        (
            const dictionary& dict,
            const word& coeffsName
        );


public:

        //- Runtime type information
        TypeName("coalescence");

    // Constructors

    //- Construct from components
    coalescence
    (
        const dictionary& dict,
        const fvMesh& mesh
    );


    //- Destructor
    virtual ~coalescence();

    // Member Functions

        //- False: the kernel depends on the relative velocity
        virtual bool pureSize() const
        {
            return false;
        }

        //- Give the efficiency the rate of growth of the particles
        virtual void setGrowthRate(const growthRateFunction& rate)
        {
            efficiency_->setGrowthRate(rate);
        }

        //- Update the frequency and the efficiency from the continuous
        //  phase once per time step; its thermo and turbulence model are
        //  looked up only where one of the two requires the update
        virtual void preUpdate();

        //- Coalescence kernel for a cell
        scalar Ka
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
