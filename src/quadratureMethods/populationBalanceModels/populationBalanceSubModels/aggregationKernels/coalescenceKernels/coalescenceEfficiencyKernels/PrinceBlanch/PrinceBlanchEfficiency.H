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
    coalescenceEfficiencyKernels::PrinceBlanch

Description
    Efficiency of coalescence of Prince and Blanch (1990): the film between
    two bubbles drains from \f$h_0\f$ to \f$h_f\f$ in a time \f$t_{ij}\f$,
    while the turbulence holds them in contact for \f$\tau_{ij}\f$,

    \f[
        P_c = \exp\left(-\frac{t_{ij}}{\tau_{ij}}\right),
        \quad
        t_{ij} = \left(\frac{r_{ij}^3 \rho_c}{16 \sigma}\right)^{1/2}
            \ln\frac{h_0}{h_f},
        \quad
        \tau_{ij} = \frac{r_{ij}^{2/3}}{\epsilon_c^{1/3}}
    \f]

    with the equivalent radius \f$r_{ij} = (1/d_i + 1/d_j)^{-1}\f$, the radius
    of each of two bubbles of the same size, as the model of OpenFOAM
    corrects equation 19 of the paper. The density is that of the thermo of
    the continuous phase.

    \vartable
        h_0         |  Initial thickness of the film, 1e-4 by default [m]
        h_f         |  Thickness at which it ruptures, 1e-8 by default [m]
        \rho_c      |  Density of the continuous phase [kg/m3]
        \sigma      |  Surface tension [N/m]
        \epsilon_c  |  Turbulent dissipation of the continuous phase [m2/s3]
    \endvartable

    Reference
    \verbatim
        "Bubble coalescence and break-up in air-sparged bubble columns"
        M J Prince, H W Blanch
        AIChE Journal
        Volume 36, Pages 1485-1499, 1990
    \endverbatim

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        efficiency          PrinceBlanch;
        h0                  1e-4;
        hf                  1e-8;
        sigma               0.07;
        ...
    }
    \endverbatim

SourceFiles
    PrinceBlanchEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef PrinceBlanchEfficiency_H
#define PrinceBlanchEfficiency_H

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
                        Class PrinceBlanch Declaration
\*---------------------------------------------------------------------------*/

class PrinceBlanch
:
    public coalescenceEfficiencyKernel
{
    // Private data

        //- Initial thickness of the film [m]
        const scalar h0_;

        //- Thickness at which the film ruptures [m]
        const scalar hf_;

        //- Surface tension
        const dimensionedScalar sigma_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Density of the continuous phase
        volScalarField rhoc_;


public:

    //- Runtime type information
    TypeName("PrinceBlanch");


    // Constructors

        //- Construct from components
        PrinceBlanch
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~PrinceBlanch();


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
