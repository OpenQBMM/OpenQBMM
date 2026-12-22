/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024 Junjie Li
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
    linnikovAggregation

Description
    Aggregation kernel of Linnikov (2008) for crystals in a supersaturated
    solution, joined by a bridge that nucleates between them. It does not
    depend on their sizes,

    \f[
        K_a = C_a K_1 \left[ 1 - \exp(-D_3 e^{-D}) \right],
        \quad
        D = \frac{D_1}{\ln(1 + \sigma) + D_2},
    \f]

    or, to the first order in \f$D_3 e^{-D}\f$,

    \f[
        K_a = C_a K_1 D_3 e^{-D},
    \f]

    the form taken where the product K1D3 is given in place of the two. The
    bridges form in a supersaturated solution alone: the kernel is zero at
    or below saturation. The parameters are

    \f[
        D_1 = \frac{4 h E_\sigma^2 N_A M}{\rho_c R^2 T^2},
        \quad
        D_2 = \frac{2 E_\sigma M}{h \rho_c R T},
        \quad
        D_3 = I_0 t_k,
    \f]

    \vartable
        sigma       | Relative supersaturation C/C_sat - 1
        K_1         | Rate constant of the collisions [m^3/s]
        h           | Height of the bridge [m]
        E_\sigma    | Specific surface energy [J/m^2]
        N_A         | Avogadro number [1/mol]
        M           | Molar mass of the crystal [kg/mol]
        \rho_c      | Density of the crystal [kg/m^3]
        I_0         | Rate of formation of the bridges [1/s]
        t_k         | Time of contact [s]
    \endvartable

    For potassium sulfate in water with 5.15% of ethanol by volume, at 21
    degrees Celsius, Linnikov (2008) gives D1 = 0.1459, D2 = 0.044 and
    K1 D3 = 9.5446e-8 1/s, the last for the rate of change of the number N of
    crystals in the vessel, dN/dt = - K_a N^2. The kernel is that of the
    number density n, dn/dt = - K_a n^2/2, so that the K1 and K1 D3 of the
    reference have to be multiplied by twice the volume of the vessel.

    \table
        Property             | Description                | Required | Default
        Ca                   | Factor C_a                 | no       | 1
        D1                   | Parameter D_1              | yes      |
        D2                   | Parameter D_2              | yes      |
        K1                   | Rate constant K_1 [m^3/s]  | without K1D3 |
        D3                   | Parameter D_3              | without K1D3 |
        K1D3                 | Product K_1 D_3 [m^3/s]    | no       |
        supersaturationField | Name of the field sigma    | no       | sigma
    \endtable

    Reference
    \verbatim
        "Mechanism of aggregation and intergrowth of crystals during bulk
        crystallization from solutions"
        O D Linnikov
        Crystal Research and Technology
        Volume 43, Pages 1268-1277, 2008
    \endverbatim

SourceFiles
    linnikovAggregation.C

\*---------------------------------------------------------------------------*/

#ifndef linnikovAggregation_H
#define linnikovAggregation_H

#include "aggregationKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
                    Class linnikovAggregation Declaration
\*---------------------------------------------------------------------------*/

class linnikovAggregation
:
    public aggregationKernel
{
    // Private data

        //- Whether the kernel is that of the first order
        const bool firstOrder_;

        //- Parameters of the bridges
        const scalar D1_;
        const scalar D2_;

        //- Rate constant of the collisions, times D3 to the first order
        const dimensionedScalar K1_;

        //- Bridges formed in a contact, of the kernel in full
        const scalar D3_;

        //- Relative supersaturation
        const volScalarField& sigma_;



public:

    //- Runtime type information
    TypeName("linnikovAggregation");


    // Constructors

        //- Construct from components
        linnikovAggregation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~linnikovAggregation() = default;


    // Member Functions

        //- Aggregation kernel of two particles [m3/s]
        virtual scalar Ka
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
