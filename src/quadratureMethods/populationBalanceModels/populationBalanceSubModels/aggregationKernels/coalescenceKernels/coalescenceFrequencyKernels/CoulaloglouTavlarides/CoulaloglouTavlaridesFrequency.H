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
    coalescenceFrequencyKernels::CoulaloglouTavlarides

Description
    Frequency of the collisions of bubbles or drops by the turbulence of the
    continuous phase of Coulaloglou and Tavlarides (1977), Eq. 37, on the
    volumes \f$v = \pi d^3/6\f$ of the two,
    \f[
        \omega = C_1 \left(v_i^{2/3} + v_j^{2/3}\right)
            \left(v_i^{2/9} + v_j^{2/9}\right)^{1/2}
            \frac{\epsilon_c^{1/3}}{1 + \alpha_d},
    \f]
    with \f$\epsilon_c\f$ the dissipation rate of the continuous phase and
    \f$\alpha_d = 1 - \alpha_c\f$, \f$\alpha_c\f$ the field
    alpha.\<continuousPhase\>, zero where that field does not exist. Its
    efficiency is CoulaloglouTavlarides.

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
        frequency           CoulaloglouTavlarides;
        ...

        frequencyCoeffs
        {
            C1              2.8;    // 2.8 by default
        }
    }
    \endverbatim

SourceFiles
    CoulaloglouTavlaridesFrequency.C

\*---------------------------------------------------------------------------*/

#ifndef CoulaloglouTavlaridesFrequency_H
#define CoulaloglouTavlaridesFrequency_H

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
                    Class CoulaloglouTavlarides Declaration
\*---------------------------------------------------------------------------*/

class CoulaloglouTavlarides
:
    public coalescenceFrequencyKernel
{
    // Private data

        //- Mesh
        const fvMesh& mesh_;

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Coefficient
        const scalar C1_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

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

        //- Take the dissipation rate and the volume fraction of the step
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
