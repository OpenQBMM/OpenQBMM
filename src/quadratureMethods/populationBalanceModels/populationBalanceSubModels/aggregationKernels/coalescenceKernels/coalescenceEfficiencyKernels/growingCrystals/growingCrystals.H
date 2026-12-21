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
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceEfficiencyKernels::growingCrystals

Description
    Abstract base class of the efficiencies of the collisions of growing
    crystals, held together by the bridge that grows between them against
    the shear of the solution.

    The rate of growth is that of the crystals of the population balance,
    reduced by the impurities where it has them. The population balances
    univariate and crystalImpurity give it; with another one, the run stops.
    The shear rate and the viscosity are those of turbulentShear.

SourceFiles
    growingCrystals.C

\*---------------------------------------------------------------------------*/

#ifndef growingCrystals_H
#define growingCrystals_H

#include "coalescenceEfficiencyKernel.H"
#include "turbulentShear.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceEfficiencyKernels
{

/*---------------------------------------------------------------------------*\
                       Class growingCrystals Declaration
\*---------------------------------------------------------------------------*/

class growingCrystals
:
    public coalescenceEfficiencyKernel
{
protected:

    // Protected data

        //- Rate of growth of a crystal of a given size in a cell
        std::function<scalar(const scalar, const label)> growthRate_;

        //- Shear rate and viscosity of the solution
        turbulentShear shear_;


public:

    // Constructors

        //- Construct from components
        growingCrystals
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~growingCrystals() = default;


    // Member Functions

        //- False: the shear rate is taken by preUpdate
        virtual bool requiresUpdate() const
        {
            return false;
        }

        //- Take the rate of growth of the crystals
        virtual void setGrowthRate
        (
            const std::function<scalar(const scalar, const label)>& rate
        )
        {
            growthRate_ = rate;
        }

        //- Take the shear rate of the step
        virtual void preUpdate();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace coalescenceEfficiencyKernels
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
