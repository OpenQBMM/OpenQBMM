/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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
    Foam::populationBalanceSubModels::growthModels::coolCrysBCFGrowth

Description
    Pure-solution growth rate of the Burton-Cabrera-Frank spiral mechanism as
    used by Kubota, Yokota and Mullin (J. Cryst. Growth 182 (1997) 86),

        G_0 = A sigma^2 tanh(B/sigma),

    for sigma > 0 and zero otherwise. The impurity factor 1 - sigma_c/sigma of
    that work is supplied by the KubotaMullin impurity incorporation model.

    \verbatim
        growthModel     coolCrysBCFGrowth;
        A               A [0 1 -1 0 0 0 0] 1e-5;
        B               0.2;
    \endverbatim

SourceFiles
    coolCrysBCFGrowth.C

\*---------------------------------------------------------------------------*/

#ifndef coolCrysBCFGrowth_H
#define coolCrysBCFGrowth_H

#include "growthModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                    Class coolCrysBCFGrowth Declaration
\*---------------------------------------------------------------------------*/

class coolCrysBCFGrowth
:
    public growthModel
{
protected:

    // Protected data

        //- Rate coefficient [m/s]
        scalar A_;

        //- Dimensionless mechanism constant
        scalar B_;

        //- Relative supersaturation
        const volScalarField& sigma_;

        //- Cell being evaluated by phaseSpaceConvection
        label activeCelli_;


    // Protected Member Functions

        //- Growth rate for a positive relative supersaturation
        virtual scalar growthLaw(const scalar sigma) const;


public:

    //- Runtime type information
    TypeName("coolCrysBCFGrowth");


    // Constructors

        //- Construct from components
        coolCrysBCFGrowth
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~coolCrysBCFGrowth() = default;


    // Member Functions

        //- Growth rate dL/dt in the cell set by phaseSpaceConvection
        virtual scalar Kg
        (
            const scalar& d,
            const label environment = 0
        ) const override;

        virtual scalar phaseSpaceConvection
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature
        ) override;

        virtual scalar phaseSpaceConvection
        (
            const labelList& momentOrder,
            const label celli,
            const velocityQuadratureApproximation& quadrature
        ) override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace growthModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
