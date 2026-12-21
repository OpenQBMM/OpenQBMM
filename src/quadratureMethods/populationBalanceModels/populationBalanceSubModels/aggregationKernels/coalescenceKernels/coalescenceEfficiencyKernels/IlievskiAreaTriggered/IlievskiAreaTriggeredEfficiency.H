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
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceEfficiencyKernels::IlievskiAreaTriggered

Description
    The efficiency of Ilievski and Livk (Ilievski) increased with the area of
    the crystals, taken as the second moment m_2 of the length,

    \f[
        P_c = P_{c, \mathrm{Ilievski}}
          + \Delta\psi \left\{
                1 - \exp\left[ -(\alpha \max(m_2 - m_{2,0}, 0))^p \right]
            \right\},
    \f]

    in a solution that grows the crystals, and zero otherwise. The increase
    is empirical.

    \table
        Property     | Description                    | Required | Default
        psiBoostMax  | Largest increase               | yes      |
        alphaAreaAgg | Coefficient alpha [m]          | yes      |
        areaPowerAgg | Exponent p                     | no       | 1
        m2Offset     | Area m_2,0 [1/m]               | no       | 0
        m2Name       | Moment m_2         | no | moment.2.populationBalance
    \endtable

    The other entries are those of Ilievski.

SourceFiles
    IlievskiAreaTriggeredEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef IlievskiAreaTriggeredEfficiency_H
#define IlievskiAreaTriggeredEfficiency_H

#include "IlievskiEfficiency.H"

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
                   Class IlievskiAreaTriggered Declaration
\*---------------------------------------------------------------------------*/

class IlievskiAreaTriggered
:
    public Ilievski
{
    // Private data

        //- Largest increase of the efficiency
        const scalar psiBoostMax_;

        //- Coefficient of the area
        const dimensionedScalar alphaAreaAgg_;

        //- Exponent of the area
        const scalar areaPowerAgg_;

        //- Area from which the efficiency increases
        const dimensionedScalar m2Offset_;

        //- Second moment of the length
        const volScalarField& m2_;



public:

    //- Runtime type information
    TypeName("IlievskiAreaTriggered");


    // Constructors

        //- Construct from components
        IlievskiAreaTriggered
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~IlievskiAreaTriggered() = default;


    // Member Functions

        //- Efficiency of the collisions of two crystals [-]
        virtual scalar Pc
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace coalescenceEfficiencyKernels
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
