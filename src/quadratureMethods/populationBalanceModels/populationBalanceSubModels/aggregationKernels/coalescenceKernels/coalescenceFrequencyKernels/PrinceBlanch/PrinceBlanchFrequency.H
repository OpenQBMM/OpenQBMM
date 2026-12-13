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
    coalescenceFrequencyKernels::PrinceBlanch

Description
    Frequency of the collisions of bubbles of Prince and Blanch (1990), the
    sum of those by the turbulence, by the difference of the rise velocities
    and by the laminar shear of the liquid, each of which can be switched
    off:
    \f[
        \omega = C_1 \pi (d_i + d_j)^2 \epsilon_c^{1/3}
            \left(d_i^{2/3} + d_j^{2/3}\right)^{1/2}
          + \frac{\pi}{4} (d_i + d_j)^2 |u_{r,i} - u_{r,j}|
          + \frac{1}{6} (d_i + d_j)^3 \dot\gamma_c,
        \quad
        u_r = \left(\frac{2.14 \sigma}{\rho_c d} + 0.505 |g| d\right)^{1/2},
    \f]
    with \f$d_i\f$ the diameter of bubble i, \f$\sigma\f$ the surface
    tension, \f$\rho_c\f$ and \f$\epsilon_c\f$ the density and dissipation
    rate of the continuous phase, and
    \f$\dot\gamma_c = \sqrt{2} |\mathrm{symm}(\nabla U_c)|\f$ the shear rate
    of U.\<continuousPhase\>. The rise velocity is the correlation of Prince
    and Blanch, not the velocity of the nodes. The efficiency PrinceBlanch
    multiplies all three terms.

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
        frequency           PrinceBlanch;
        turbulence          on;
        buoyancy            on;
        laminarShear        off;
        sigma               0.07;
        ...

        frequencyCoeffs
        {
            C1              0.356;  // 0.356 by default
        }
    }
    \endverbatim

SourceFiles
    PrinceBlanchFrequency.C

\*---------------------------------------------------------------------------*/

#ifndef PrinceBlanchFrequency_H
#define PrinceBlanchFrequency_H

#include "coalescenceFrequencyKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceFrequencyKernels
{

/*---------------------------------------------------------------------------*\
                        Class PrinceBlanch Declaration
\*---------------------------------------------------------------------------*/

class PrinceBlanch
:
    public coalescenceFrequencyKernel
{
    // Private data

        //- Mesh
        const fvMesh& mesh_;

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Coefficient of the turbulent collisions
        const scalar C1_;

        //- Collisions by the turbulence
        const Switch turbulence_;

        //- Collisions by the difference of the rise velocities
        const Switch buoyancy_;

        //- Collisions by the laminar shear of the continuous phase
        const Switch laminarShear_;

        //- Surface tension
        const dimensionedScalar sigma_;

        //- Magnitude of the gravitational acceleration
        scalar g_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Density of the continuous phase
        volScalarField rhoc_;

        //- Shear rate of the continuous phase
        volScalarField shearRate_;


    // Private Member Functions

        //- The rise velocity of a bubble of the diameter given
        scalar riseVelocity(const scalar d, const label celli) const;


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

        //- The frequency of the collisions of two bubbles
        virtual scalar omega
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace coalescenceFrequencyKernels
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
