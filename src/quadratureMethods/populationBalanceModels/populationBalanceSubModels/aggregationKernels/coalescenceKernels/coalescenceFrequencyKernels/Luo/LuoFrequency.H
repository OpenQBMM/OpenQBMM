/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2015-2026 Alberto Passalacqua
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
    coalescenceFrequencyKernels::Luo

Description
    Frequency of the collisions of bubbles by the turbulence of the liquid
    of Luo (1993): the cross-section of the collision times the mean
    approach velocity of the two,

    \f[
        \omega = \frac{\pi}{4}(d_i + d_j)^2 u_{rel},
        \quad
        u_{rel} = \sqrt{\beta} \epsilon_f^{1/3}(d_i^{2/3} + d_j^{2/3})^{1/2}
    \f]

    the velocity of an eddy of the size d of a bubble being
    \f$\sqrt{\beta} (\epsilon_f d)^{1/3}\f$.

    \vartable
        \epsilon_f  |  Turbulent dissipation rate of the liquid [m2/s3]
        d_i         |  Diameter of bubble i [m]
        d_j         |  Diameter of bubble j [m]
        \beta       |  Coefficient, 2.05 by default [-]
    \endvartable

    Reference
    \verbatim
        "Coalescence, breakup and liquid circulation in bubble column
        reactors"
        H Luo
        PhD Thesis, The Norwegian Institute of Technology, Trondheim, 1993
    \endverbatim

SourceFiles
    LuoFrequecy.C

\*---------------------------------------------------------------------------*/

#ifndef LuoFrequency_H
#define LuoFrequency_H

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
                            Class Luo Declaration
\*---------------------------------------------------------------------------*/

class Luo
:
    public coalescenceFrequencyKernel
{
    // Private data

        //- Coefficient of the velocity of the eddies
        const scalar beta_;

        //- Turbulent dissipation rate of the liquid
        volScalarField epsilonf_;


public:

        //- Runtime type information
        TypeName("Luo");


    // Constructors

        //- Construct from components
        Luo
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~Luo();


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
