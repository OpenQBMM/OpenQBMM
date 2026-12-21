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
    Foam::populationBalanceSubModels::impurityIncorporationModels::adsorptionControlled

Description
    Base class for models in which the adsorbed impurity is buried by the
    advancing surface at the flux eta*rhoi*G_L*theta per unit area. The deposit
    ratio is

        r_inc = C theta,    C = eta rhoi surfaceFactor/(3 rhoHost kv),

    and rMax = C because theta <= 1. Derived classes supply the coverage and
    the growth inhibition factor.

    \verbatim
        eta             2.18e-4;        // incorporation coefficient
        rhoi            1200;           // impurity density [kg/m3]
        surfaceFactor   3.14159265359;  // surface shape factor (default pi)
        rMax            2.24e-4;        // optional, must be >= C
    \endverbatim

SourceFiles
    adsorptionControlled.C

\*---------------------------------------------------------------------------*/

#ifndef adsorptionControlled_H
#define adsorptionControlled_H

#include "impurityIncorporationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class adsorptionControlled Declaration
\*---------------------------------------------------------------------------*/

class adsorptionControlled
:
    public impurityIncorporationModel
{
protected:

    // Protected data

        //- Incorporation coefficient
        scalar eta_;

        //- Impurity density [kg/m3]
        scalar rhoi_;

        //- Surface shape factor
        scalar surfaceFactor_;

        //- Deposit ratio at full coverage
        scalar C_;

        //- Upper bound of the deposit ratio
        scalar rMax_;


    // Protected Member Functions

        //- Deposit ratio C*theta
        virtual scalar latticeDepositRatio
        (
            const label celli,
            const scalar growthRate
        ) const override;

public:

    //- Runtime type information
    TypeName("adsorptionControlled");


    // Constructors

        //- Construct from a coefficient dictionary, mesh and host properties
        adsorptionControlled
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const scalar rhoHost,
            const scalar volumeShapeFactor
        );


    //- Destructor
    virtual ~adsorptionControlled() = default;


    // Member Functions

        //- Upper bound of the deposit ratio used to normalize x
        virtual scalar rMax() const override
        {
            return rMax_;
        }

        //- Deposit ratio at full coverage
        scalar incorporationCoefficient() const
        {
            return C_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
