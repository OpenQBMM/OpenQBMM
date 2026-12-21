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
    Foam::populationBalanceSubModels::impurityIncorporationModels::BPS

Description
    Burton-Prim-Slichter effective partition coefficient (J. Chem. Phys. 21
    (1953) 1987),

        k_eff = k_eq/[k_eq + (1 - k_eq) exp(-G_L deltaB/D)],
        r_inc = k_eff Ci/C.

    Wilson (J. Cryst. Growth 44 (1978) 247) showed that deltaB is a model
    parameter and not the diffusion boundary-layer thickness; the value of
    k_eff is unchanged by that reinterpretation.

    \verbatim
        impurityIncorporationModel BPS;
        keq     0.05;
        deltaB  deltaB [0 1 0 0 0 0 0] 1e-5;
        D       D [0 2 -1 0 0 0 0] 1e-9;
    \endverbatim

SourceFiles
    BPS.C

\*---------------------------------------------------------------------------*/

#ifndef BPS_H
#define BPS_H

#include "partitionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class BPS Declaration
\*---------------------------------------------------------------------------*/

class BPS
:
    public partitionControlled
{
    // Private data

        //- Equilibrium partition coefficient
        scalar keq_;

        //- Boundary-layer parameter [m]
        scalar deltaB_;

        //- Impurity diffusivity [m2/s]
        scalar D_;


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
    TypeName("BPS");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        BPS
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~BPS() = default;


    // Member Functions

        //- k_eq/[k_eq + (1 - k_eq) exp(-G deltaB/D)]
        static scalar effectiveCoefficient
        (
            const scalar keq,
            const scalar growthRate,
            const scalar deltaB,
            const scalar D
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
