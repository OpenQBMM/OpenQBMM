/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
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
    coalescenceFrequencyKernels::LehrMilliesMewes

Description
    Frequency of the collisions of bubbles of Lehr, Millies and Mewes
    (2002): the cross-section of the collision times the characteristic
    velocity of the two, the larger of that of the turbulence and of the
    difference of their velocities,

    \f[
        \omega = \frac{\pi}{4} (d_i + d_j)^2 u',
        \quad
        u' = \max\left(
            \sqrt{2} \epsilon_c^{1/3} (d_i^{2/3} + d_j^{2/3})^{1/2},
            |U_i - U_j|
        \right)
    \f]

    the velocities those of the nodes. Its efficiency is LehrMilliesMewes
    among the efficiencies, which limits the velocity to the critical one
    of coalescence: the two give the model of OpenFOAM.

    \vartable
        \epsilon_c  |  Turbulent dissipation of the continuous phase [m2/s3]
        U_i         |  Velocity of bubble i [m/s]
    \endvartable

    Reference
    \verbatim
        "Bubble-size distributions and flow fields in bubble columns"
        F Lehr, M Millies, D Mewes
        AIChE Journal
        Volume 48, Pages 2426-2443, 2002
    \endverbatim

SourceFiles
    LehrMilliesMewesFrequency.C

\*---------------------------------------------------------------------------*/

#ifndef LehrMilliesMewesFrequency_H
#define LehrMilliesMewesFrequency_H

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
                      Class LehrMilliesMewes Declaration
\*---------------------------------------------------------------------------*/

class LehrMilliesMewes
:
    public coalescenceFrequencyKernel
{
    // Private data

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;


public:

    //- Runtime type information
    TypeName("LehrMilliesMewes");


    // Constructors

        //- Construct from components
        LehrMilliesMewes
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~LehrMilliesMewes();


    // Member Functions

        //- Take the dissipation rate of the step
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
