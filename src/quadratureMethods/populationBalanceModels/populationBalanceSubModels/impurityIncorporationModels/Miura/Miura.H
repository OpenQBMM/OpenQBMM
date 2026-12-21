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
    Foam::populationBalanceSubModels::impurityIncorporationModels::Miura

Description
    Partition coefficient of Miura (J. Cryst. Growth 549 (2020) 125867) from
    the Burton-Cabrera-Frank model extended to impurity molecules, Eq. (22),

        K = k1 k3 S/{k1 k3/Ke
              + [tanh(l)/tanh(l/k1)]
                [1 + k2 tanh(l/k1)/betaI]/[1 + tanh(l)/betaH] (S - 1)},

    with S = 1 + sigma the supersaturation ratio of the host and, for spiral
    growth, the dimensionless step spacing l = lambda0/ln(S). k1, k2 and k3
    are the impurity-to-host ratios of surface diffusion length, surface
    diffusion velocity and adsorption coefficient; betaH and betaI are the
    dimensionless step kinetic coefficients; Ke is the equilibrium value
    recovered at S = 1. The deposit ratio is r_inc = K Ci/C.

    \verbatim
        impurityIncorporationModel Miura;
        kappa1  1.0;
        kappa2  1.0;
        kappa3  0.5;
        Ke      0.1;
        betaH   1.0;
        betaI   1.0;
        lambda0 1.0;        // lambda0/d_h
    \endverbatim

SourceFiles
    Miura.C

\*---------------------------------------------------------------------------*/

#ifndef Miura_H
#define Miura_H

#include "partitionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class Miura Declaration
\*---------------------------------------------------------------------------*/

class Miura
:
    public partitionControlled
{
    // Private data

        //- Ratios of diffusion length, diffusion velocity and adsorption
        //  coefficient, impurity to host
        scalar kappa1_;
        scalar kappa2_;
        scalar kappa3_;

        //- Equilibrium partition coefficient
        scalar Ke_;

        //- Dimensionless step kinetic coefficients of host and impurity
        scalar betaH_;
        scalar betaI_;

        //- Dimensionless spiral step-spacing constant lambda0/d_h
        scalar lambda0_;


protected:

    // Protected Member Functions

        //- Solid/liquid partition coefficient of the deposit
        virtual scalar partitionCoefficient
        (
            const label celli,
            const scalar growthRate
        ) const override;

public:

    //- Runtime type information
    TypeName("Miura");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        Miura
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~Miura() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
