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
    Foam::populationBalanceSubModels::breakupKernels::LaakkonenAlopaeusAittamaa

Description
    Breakup frequency of bubbles in a turbulent liquid of Laakkonen,
    Alopaeus and Aittamaa (2006), on the form of Alopaeus et al. (2002):
    \f[
        K_b = C_1 \epsilon_c^{1/3}
            \mathrm{erfc}\left(
                \sqrt{
                    C_2 \frac{\sigma}{\rho_c \epsilon_c^{2/3} d^{5/3}}
                  + C_3 \frac{\mu_c}
                        {\sqrt{\rho_c \rho_d}\, \epsilon_c^{1/3} d^{4/3}}
                }
            \right),
    \f]
    with d the diameter of the bubble, \f$\rho_d\f$ the density of its gas,
    that of the node where the nodes carry their own, \f$\sigma\f$ the
    surface tension, and \f$\rho_c\f$, \f$\mu_c\f$ and \f$\epsilon_c\f$ the
    density, viscosity and dissipation rate of the continuous phase. Cb of
    breakupKernel is not used.

    References
    \verbatim
        "Validation of bubble breakage, coalescence and mass transfer models
        for gas-liquid dispersion in agitated vessel"
        M Laakkonen, V Alopaeus, J Aittamaa
        Chemical Engineering Science
        Volume 61, Pages 218-228, 2006

        "Simulation of the population balances for liquid-liquid systems in
        a nonideal stirred tank. Part 2 - parameter fitting and the use of
        the multiblock model for dense dispersions"
        V Alopaeus, J Koskinen, K I Keskinen, J Majander
        Chemical Engineering Science
        Volume 57, Pages 1815-1825, 2002
    \endverbatim

Usage
    \verbatim
    breakupKernel
    {
        breakupKernel       LaakkonenAlopaeusAittamaa;
        continuousPhase     water;
        C1                  6.0;    // [m^-2/3], 6.0 by default
        C2                  0.04;   // 0.04 by default
        C3                  0.01;   // 0.01 by default
        sigma               0.07;

        daughterDistribution
        {
            daughterDistribution uniform;
        }
    }
    \endverbatim

SourceFiles
    LaakkonenAlopaeusAittamaa.C

\*---------------------------------------------------------------------------*/

#ifndef LaakkonenAlopaeusAittamaa_H
#define LaakkonenAlopaeusAittamaa_H

#include "breakupKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{

/*---------------------------------------------------------------------------*\
                  Class LaakkonenAlopaeusAittamaa Declaration
\*---------------------------------------------------------------------------*/

class LaakkonenAlopaeusAittamaa
:
    public breakupKernel
{
    // Private data

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Coefficient [m^-2/3]
        const scalar C1_;

        //- Coefficient of the surface tension
        const scalar C2_;

        //- Coefficient of the viscosity
        const scalar C3_;

        //- Surface tension
        const dimensionedScalar sigma_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Viscosity of the continuous phase
        volScalarField muc_;

        //- Density of the continuous phase
        volScalarField rhoc_;


public:

    //- Runtime type information
    TypeName("LaakkonenAlopaeusAittamaa");


    // Constructors

        //- Construct from components
        LaakkonenAlopaeusAittamaa
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~LaakkonenAlopaeusAittamaa();


    // Member Functions

        //- Take the properties of the continuous phase of the step, and
        //  update the daughter distribution
        virtual void preUpdate();

        //- A fatal error: the kernel needs the diameter of a bubble and the
        //  density of its gas, which nodeKb takes
        virtual scalar Kb
        (
            const scalar& abscissa,
            const label celli,
            const label environment = 0
        ) const;

        //- The breakup frequency of the bubbles of a node
        virtual scalar nodeKb
        (
            const scalar& abscissa,
            const scalar& d,
            const scalar& rho,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace breakupKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
