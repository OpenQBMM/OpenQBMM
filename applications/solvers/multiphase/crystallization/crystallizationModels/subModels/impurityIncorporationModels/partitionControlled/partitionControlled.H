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
    Foam::populationBalanceSubModels::impurityIncorporationModels::partitionControlled

Description
    Base class for models that give the deposit composition through a
    solid/liquid partition coefficient K = (Ci/Ch)_solid/(Ci/Ch)_liquid, so

        r_inc = K Ci/C

    with Ci and C the dissolved mass concentrations (the molar masses cancel
    when both ratios share one basis). The growth factor is taken from an
    optional adsorption model; without it the crystals grow at G_0.

    \verbatim
        rMax    1.0e-3;         // upper bound of r_inc, required

        inhibitionModel         // optional
        {
            impurityIncorporationModel KubotaMullin;
            ...
        }
    \endverbatim

SourceFiles
    partitionControlled.C

\*---------------------------------------------------------------------------*/

#ifndef partitionControlled_H
#define partitionControlled_H

#include "impurityIncorporationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class partitionControlled Declaration
\*---------------------------------------------------------------------------*/

class partitionControlled
:
    public impurityIncorporationModel
{
protected:

    // Protected data

        //- Upper bound of the deposit ratio
        scalar rMax_;

        //- Optional model supplying the coverage and growth factor
        autoPtr<impurityIncorporationModel> inhibition_;


    // Protected Member Functions

        //- Dissolved impurity-to-solute mass ratio in a cell
        scalar concentrationRatio(const label celli) const;

        //- Surface coverage from the inhibition model, zero without it
        virtual scalar calcCoverage(const label celli) const override;

        //- Growth factor from the inhibition model, one without it
        virtual scalar calcGrowthFactor
        (
            const label celli,
            const scalar coverage
        ) const override;

        //- Solid/liquid partition coefficient of the deposit
        virtual scalar partitionCoefficient
        (
            const label celli,
            const scalar growthRate
        ) const = 0;

        //- Deposit ratio K*Ci/C
        virtual scalar latticeDepositRatio
        (
            const label celli,
            const scalar growthRate
        ) const override;

public:

    //- Runtime type information
    TypeName("partitionControlled");


    // Constructors

        //- Construct from a coefficient dictionary, mesh and host properties
        partitionControlled
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const scalar rhoHost,
            const scalar volumeShapeFactor
        );


    //- Destructor
    virtual ~partitionControlled() = default;


    // Member Functions

        //- Update the inhibition model, then the coverage and growth factor
        virtual void correct() override;

        //- Upper bound of the deposit ratio used to normalize x
        virtual scalar rMax() const override
        {
            return rMax_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
