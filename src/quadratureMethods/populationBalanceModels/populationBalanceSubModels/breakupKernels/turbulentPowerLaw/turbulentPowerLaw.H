/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::breakupKernels::turbulentPowerLaw

Description
    Breakup frequency of a particle in a turbulent continuous phase as a
    power law of the dissipation rate, the kinematic viscosity and the size:
    \f[
        K_b = C_b \, \varepsilon^{a} \, \nu^{b} \, \xi^{c}
    \f]
    With a = 3/4, b = -5/4 and c = 1 the frequency is
    \f$ C_b \xi/(\eta \tau_\eta) \f$, the size over the Kolmogorov length
    times the Kolmogorov rate.

    \vartable
        C_b         |  Coefficient, dimensionless in the dictionary, in the
                       units that make \f$ K_b \f$ a rate [1/s]
        a, b, c     |  Exponents epsilonExp, nuExp and sizeExp [-]
        \varepsilon |  Turbulent dissipation rate of the continuous phase
                       [m2/s3]
        \nu         |  Kinematic viscosity of the continuous phase,
                       \f$ \mu/\rho \f$ [m2/s]
        \xi         |  Size abscissa of the particle
        \eta        |  Kolmogorov length, \f$ (\nu^3/\varepsilon)^{1/4} \f$
        \tau_\eta   |  Kolmogorov time, \f$ (\nu/\varepsilon)^{1/2} \f$
    \endvartable

Usage
    \verbatim
    breakupKernel
    {
        breakupKernel       turbulentPowerLaw;
        Cb                  Cb [0 0 0 0 0 0 0] 6.0e-4;
        epsilonExp          0.75;
        nuExp               -1.25;
        sizeExp             1.0;

        daughterDistribution
        {
            daughterDistribution symmetricFragmentation;
        }
    }
    \endverbatim

    \table
        Property        | Description                 | Required | Default
        Cb              | Coefficient                 | yes      |
        epsilonExp      | Exponent a                  | yes      |
        nuExp           | Exponent b                  | yes      |
        sizeExp         | Exponent c                  | yes      |
        continuousPhase | Continuous phase            | no       | none
        mu              | Field of the viscosity      | no       | thermo:mu
        rho             | Field of the density        | no       | rho
    \endtable

    The fields mu and rho are taken in the group of the continuous phase
    (thermo:mu.<continuousPhase>, rho.<continuousPhase>) unless named.

    The dissipation rate is that of the turbulence model of the continuous
    phase.

SourceFiles
    turbulentPowerLaw.C

\*---------------------------------------------------------------------------*/

#ifndef turbulentPowerLaw_H
#define turbulentPowerLaw_H

#include "breakupKernel.H"
#include "turbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{

/*---------------------------------------------------------------------------*\
                    Class turbulentPowerLaw Declaration
\*---------------------------------------------------------------------------*/

class turbulentPowerLaw
:
    public breakupKernel
{
private:

    // Private data

        //- Continuous phase name
        const word continuousPhase_;

        //- Model coefficient
        dimensionedScalar Cb_;

        //- Exponent of the turbulent dissipation rate
        scalar epsilonExp_;

        //- Exponent of the kinematic viscosity
        scalar nuExp_;

        //- Exponent of the abscissa
        scalar sizeExp_;

        //- Turbulence model
        const turbulenceModel& flTurb_;

        //- Turbulent dissipation rate of the time step turbulenceTimeIndex_,
        //  a copy of the field of the turbulence model
        mutable tmp<volScalarField> epsilon_;

        //- Time step epsilon_ was taken at
        mutable label turbulenceTimeIndex_;

        //- Dynamic viscosity
        const volScalarField& mu_;

        //- Density
        const volScalarField& rho_;


    // Private Member Functions

        //- Turbulent dissipation rate, taken from the turbulence model once
        //  per time step
        const volScalarField& epsilon() const;


public:

        //- Runtime type information
        TypeName("turbulentPowerLaw");


    // Constructors

        //- Construct from components
        turbulentPowerLaw
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~turbulentPowerLaw();


    // Member Functions

        //- Breakup kernel
        virtual scalar Kb
        (
            const scalar& abscissa,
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
