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
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceFrequencyKernels::SaffmanTurner

Description
    Frequency of the collisions of particles smaller than the Kolmogorov
    scale \f$(\nu_c^3/\epsilon_c)^{1/4}\f$ of the continuous phase (Saffman
    and Turner 1956): the particles follow the linear velocity of the
    viscous subrange and are brought together by its strain rate,
    \f[
        \omega = C (d_i + d_j)^3 \sqrt{\frac{\epsilon_c}{\nu_c}},
    \f]
    with \f$d_i\f$ the diameter of particle i, \f$\epsilon_c\f$ and
    \f$\nu_c\f$ the dissipation rate and kinematic viscosity of the
    continuous phase, and \f$C = (8\pi/15)^{1/2}/8 = 0.1618\f$ the
    coefficient of Saffman and Turner on the diameters. It applies to
    bubbles of 10 to 100 um in a liquid, where the inertial-subrange
    kernels do not.

    With C = 1/6 it is the frequency of Smoluchowski in a laminar shear, of
    rate \f$(\epsilon_c/\nu_c)^{1/2}\f$, which the kernels of the
    aggregation of crystals are written on: the two describe the same
    collisions and are not to be added. The dissipation rate and the
    viscosity can be given in the dictionary (turbulentShear).

    Reference
    \verbatim
        "On the collision of drops in turbulent clouds"
        P G Saffman, J S Turner
        Journal of Fluid Mechanics
        Volume 1, Pages 16-30, 1956
    \endverbatim

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        frequency           SaffmanTurner;
        C                   0.1618; // 0.1618 by default
        efficiency          constant;
        Ceff                0.5;
        sigma               0.07;
        ...
    }
    \endverbatim

SourceFiles
    SaffmanTurnerFrequency.C

\*---------------------------------------------------------------------------*/

#ifndef SaffmanTurnerFrequency_H
#define SaffmanTurnerFrequency_H

#include "coalescenceFrequencyKernel.H"
#include "turbulentShear.H"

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
                        Class SaffmanTurner Declaration
\*---------------------------------------------------------------------------*/

class SaffmanTurner
:
    public coalescenceFrequencyKernel
{
    // Private data

        //- Coefficient of the kernel on the diameters
        const scalar C_;

        //- Shear rate of the continuous phase
        turbulentShear shear_;


public:

    //- Runtime type information
    TypeName("SaffmanTurner");


    // Constructors

        //- Construct from components
        SaffmanTurner
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~SaffmanTurner();


    // Member Functions

        //- False: the shear rate is taken by preUpdate
        virtual bool requiresUpdate() const
        {
            return false;
        }

        //- Take the shear rate of the step
        virtual void preUpdate();

        //- The frequency of the collisions of two particles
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
