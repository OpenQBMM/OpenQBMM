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
    Foam::populationBalanceSubModels::impurityIncorporationModels::Schutt

Description
    Solubility-based equilibrium partition coefficient of Schutt et al.
    (J. Cryst. Growth 311 (2009) 4062) for unit activity-coefficient ratio and
    negligible vibrational entropy,

        K_I = (xHsat/xIsat) exp(-deltaH/(R T)),

    used as k_eq in the Burton-Prim-Slichter equation, see BPS:

        r_inc = k_eff(K_I, G_L) Ci/C.

    \verbatim
        impurityIncorporationModel Schutt;
        xHsat   0.03;       // saturation mole fraction of the host
        xIsat   0.01;       // saturation mole fraction of the impurity
        deltaH  1.2e4;      // dissolution enthalpy of the impurity in the
                            // solid [J/mol]
        deltaB  deltaB [0 1 0 0 0 0 0] 1e-5;
        D       D [0 2 -1 0 0 0 0] 1e-9;
    \endverbatim

SourceFiles
    Schutt.C

\*---------------------------------------------------------------------------*/

#ifndef Schutt_H
#define Schutt_H

#include "partitionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class Schutt Declaration
\*---------------------------------------------------------------------------*/

class Schutt
:
    public partitionControlled
{
    // Private data

        //- Saturation mole fractions of host and impurity
        scalar xHsat_;
        scalar xIsat_;

        //- Dissolution enthalpy of the impurity in the solid [J/mol]
        scalar deltaH_;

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
    TypeName("Schutt");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        Schutt
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~Schutt() = default;


    // Member Functions

        //- Equilibrium partition coefficient K_I at the cell temperature
        scalar equilibriumCoefficient(const label celli) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
