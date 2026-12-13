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
    coalescenceEfficiencyKernels::LehrMilliesMewes

Description
    Efficiency of coalescence of Lehr, Millies and Mewes (2002): two bubbles
    coalesce when they approach each other slower than a critical velocity,
    and the more so the less room the others leave them,
    \f[
        P_c = \min\left(\frac{u_{crit}}{u'}, 1\right)
            \exp\left[
                - \left(\frac{\alpha_{max}^{1/3}}{\alpha^{1/3}} - 1\right)^2
            \right],
    \f]
    with \f$u'\f$ the characteristic velocity of the frequency
    LehrMilliesMewes, \f$u_{crit}\f$ the critical velocity,
    \f$\alpha_{max}\f$ the maximum packing and \f$\alpha = 1 - \alpha_c\f$
    the volume fraction of the bubbles, \f$\alpha_c\f$ the field
    alpha.\<continuousPhase\> bounded below by residualAlpha. Without that
    field the packing does not limit the efficiency.

    Reference
    \verbatim
        "Bubble-size distributions and flow fields in bubble columns"
        F Lehr, M Millies, D Mewes
        AIChE Journal
        Volume 48, Pages 2426-2443, 2002
    \endverbatim

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        frequency           LehrMilliesMewes;
        efficiency          LehrMilliesMewes;
        uCrit               0.08;   // [m/s], 0.08 by default
        alphaMax            0.6;    // 0.6 by default
        residualAlpha       1e-6;
    }
    \endverbatim

SourceFiles
    LehrMilliesMewesEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef LehrMilliesMewesEfficiency_H
#define LehrMilliesMewesEfficiency_H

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
                      Class LehrMilliesMewes Declaration
\*---------------------------------------------------------------------------*/

class LehrMilliesMewes
:
    public coalescenceEfficiencyKernel
{
    // Private data

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Critical velocity of coalescence [m/s]
        const scalar uCrit_;

        //- Maximum packing of the bubbles
        const scalar alphaMax_;

        //- Smallest volume fraction of the bubbles taken
        const scalar residualAlpha_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Volume fraction of the bubbles
        volScalarField alphad_;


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

        //- Take the dissipation rate and the volume fraction of the step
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
