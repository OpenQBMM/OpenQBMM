/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024 Junjie Li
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
    coalescenceEfficiencyKernels::Ilievski

Description
    Efficiency of the collisions of growing crystals of Ilievski and Livk
    (2006), a correlation for a stirred vessel,

    \f[
        P_c = \psi_0 \left[
            1 + C \mu^{3/2}
            \left( \frac{\dot{\gamma}^2}{U_\mathrm{tip}} \right)^{9/4}
            \left( \frac{L_{10}}{G} \right)^3
        \right]^{-1},
    \f]

    the same for every pair, with \f$\mu\f$ the viscosity of the solution,
    \f$\dot{\gamma}\f$ the shear rate, \f$U_\mathrm{tip}\f$ the speed of the
    tip of the impeller, \f$L_{10} = m_1/m_0\f$ the mean size of the crystals
    and G their growth rate at that size. C is written for quantities in SI
    units. For gibbsite psi_0 = 4.2e-4 and C = 6.25e-19. The crystals of a
    solution that does not grow them do not aggregate.

    The growth rate is that of the law of the dictionary growthModel, which
    has to be that of the case. The weights of the quadrature are number
    densities and its size a length.

    \table
        Property     | Description                    | Required | Default
        psi0         | Efficiency without shear psi_0 | yes      |
        CIlievski    | Coefficient C                  | yes      |
        Utip         | Speed of the tip [m/s]         | yes      |
        growthModel  | Dictionary of the growth law   | yes      |
        m0Name       | Moment m_0         | no | moment.0.populationBalance
        m1Name       | Moment m_1         | no | moment.1.populationBalance
    \endtable

    The dissipation rate, the viscosity and the density can be given as well
    (turbulentShear).

    Reference
    \verbatim
        "An agglomeration efficiency model for gibbsite precipitation in a
        turbulently stirred vessel"
        D Ilievski, I Livk
        Chemical Engineering Science
        Volume 61, Pages 2010-2022, 2006
    \endverbatim

SourceFiles
    IlievskiEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef IlievskiEfficiency_H
#define IlievskiEfficiency_H

#include "coalescenceEfficiencyKernel.H"
#include "turbulentShear.H"
#include "growthModel.H"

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
                          Class Ilievski Declaration
\*---------------------------------------------------------------------------*/

class Ilievski
:
    public coalescenceEfficiencyKernel
{
    // Private data

        //- Efficiency without shear
        const scalar psi0_;

        //- Coefficient of the shear
        const scalar CIlievski_;

        //- Speed of the tip of the impeller
        const dimensionedScalar Utip_;

        //- Shear rate and viscosity of the solution
        turbulentShear shear_;

        //- Law of growth
        autoPtr<growthModel> growthModel_;

        //- Moments of order zero and one of the length
        const volScalarField& m0_;
        const volScalarField& m1_;



public:

    //- Runtime type information
    TypeName("Ilievski");


    // Constructors

        //- Construct from components
        Ilievski
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~Ilievski() = default;


    // Member Functions

        //- False: the shear rate is taken by preUpdate
        virtual bool requiresUpdate() const
        {
            return false;
        }

        //- Take the shear rate of the step
        virtual void preUpdate();

        //- Efficiency of the collisions of two crystals [-]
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
