/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2019 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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
    coalescenceEfficiencyKernels::CoulaloglouTavlarides

Description
    Efficiency of coalescence of Coulaloglou and Tavlarides (1977), eq. 37:
    the film between two bubbles or drops drains in the time the turbulence
    holds them together, on the volumes of the two,

    \f[
        P_c = \exp\left[
            - C_2 \frac{\mu_c \rho_c \epsilon_c}{\sigma^2 (1 + \alpha_d)^3}
              \left(
                  \frac{v_i^{1/3} v_j^{1/3}}{v_i^{1/3} + v_j^{1/3}}
              \right)^4
        \right]
    \f]

    with \f$v = \pi d^3/6\f$ and \f$\alpha_d = 1 - \alpha_c\f$, as in the
    frequency CoulaloglouTavlarides. The viscosity and the density are those
    of the thermo of the continuous phase.

    \vartable
        C_2         |  Coefficient, 1.83e9 by default [1/m2]
        \mu_c       |  Viscosity of the continuous phase [Pa s]
        \rho_c      |  Density of the continuous phase [kg/m3]
        \epsilon_c  |  Turbulent dissipation of the continuous phase [m2/s3]
        \sigma      |  Surface tension [N/m]
        \alpha_d    |  Volume fraction of the dispersed phase [-]
    \endvartable

    Reference
    \verbatim
        "Description of interaction processes in agitated liquid-liquid
        dispersions"
        C A Coulaloglou, L L Tavlarides
        Chemical Engineering Science
        Volume 32, Pages 1289-1297, 1977
    \endverbatim

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        efficiency          CoulaloglouTavlarides;
        C2                  1.83e9;
        sigma               0.07;
        ...
    }
    \endverbatim

SourceFiles
    CoulaloglouTavlaridesEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef CoulaloglouTavlaridesEfficiency_H
#define CoulaloglouTavlaridesEfficiency_H

#include "coalescenceEfficiencyKernel.H"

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
                    Class CoulaloglouTavlarides Declaration
\*---------------------------------------------------------------------------*/

class CoulaloglouTavlarides
:
    public coalescenceEfficiencyKernel
{
    // Private data

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Coefficient [1/m2]
        const scalar C2_;

        //- Surface tension
        const dimensionedScalar sigma_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Viscosity of the continuous phase
        volScalarField muc_;

        //- Density of the continuous phase
        volScalarField rhoc_;

        //- Volume fraction of the dispersed phase
        volScalarField alphad_;


public:

    //- Runtime type information
    TypeName("CoulaloglouTavlarides");


    // Constructors

        //- Construct from components
        CoulaloglouTavlarides
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~CoulaloglouTavlarides();


    // Member Functions

        //- Take the properties of the continuous phase of the step
        virtual void update
        (
            const fluidThermo& thermo,
            const turbulenceModel& turb
        );

        //- The efficiency of coalescence of two bubbles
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
