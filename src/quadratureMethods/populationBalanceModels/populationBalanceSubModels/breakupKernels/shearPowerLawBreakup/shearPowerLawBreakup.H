/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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
    Foam::populationBalanceSubModels::breakupKernels::
    shearPowerLawBreakup

Description
    Breakup of aggregates by the shear of the continuous phase,

    \f[
        K_b = b^* \dot{\gamma}^a L^c,
        \quad
        \dot{\gamma} = \sqrt{\frac{\epsilon}{\nu}},
    \f]

    as used by Xiao et al. (2026), equations 32 and 33, with L the length of
    the aggregate, the abscissa of the quadrature, and
    \f$\dot{\gamma}\f$ the shear rate (turbulentShear). Cb is not used.

    \table
        Property        | Description                       | Required | Default
        bStar           | Coefficient b^* [m^-c s^(a - 1)]  | yes      |
        shearExponent   | Exponent a                        | yes      |
        sizeExponent    | Exponent c                        | yes      |
        continuousPhase | Name of the continuous phase      | no       | none
    \endtable

    The dissipation rate and the viscosity can be given as well
    (turbulentShear).

    Reference
    \verbatim
        Xiao et al.
        Chemical Engineering Journal
        Volume 538, 2026
    \endverbatim

SourceFiles
    shearPowerLawBreakup.C

\*---------------------------------------------------------------------------*/

#ifndef shearPowerLawBreakup_H
#define shearPowerLawBreakup_H

#include "breakupKernel.H"
#include "turbulentShear.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{

/*---------------------------------------------------------------------------*\
                    Class shearPowerLawBreakup Declaration
\*---------------------------------------------------------------------------*/

class shearPowerLawBreakup
:
    public breakupKernel
{
    // Private data

        //- Exponent of the shear rate
        const scalar shearExponent_;

        //- Exponent of the length
        const scalar sizeExponent_;

        //- Coefficient
        const dimensionedScalar bStar_;

        //- Shear rate of the continuous phase
        turbulentShear shear_;



public:

    //- Runtime type information
    TypeName("shearPowerLawBreakup");


    // Constructors

        //- Construct from components
        shearPowerLawBreakup
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~shearPowerLawBreakup() = default;


    // Member Functions

        //- Take the shear rate of the step
        virtual void preUpdate();

        //- Breakup frequency of an aggregate of the given length [1/s]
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
