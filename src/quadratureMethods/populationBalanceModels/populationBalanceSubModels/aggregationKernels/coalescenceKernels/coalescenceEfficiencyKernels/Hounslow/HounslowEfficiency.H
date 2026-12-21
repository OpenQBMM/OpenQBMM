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
    coalescenceEfficiencyKernels::Hounslow

Description
    Efficiency of the collisions of growing crystals of Hounslow et al.
    (2013). Two crystals stay together if the bridge that grows between them
    withstands the shear, which the Mumtaz number measures,

    \f[
        M = \frac{\sigma_Y L^* G}{\dot{\gamma}^2 \mu d_i d_j},
    \f]

    with \f$\sigma_Y\f$ the yield strength of the bridge, \f$L^*\f$ the
    length of the contact, G the growth rate, \f$\dot{\gamma}\f$ the shear
    rate, \f$\mu\f$ the viscosity of the solution and the size of the pair
    the geometric mean of the two, which Pitt and Hounslow (2015) find to fit
    the measurements as well as its correction for unequal sizes, or better.
    The efficiency is a log-normal distribution of M,

    \f[
        P_c = \frac{1}{2} \left[
            1 + \mathrm{erf}\left(
                \frac{\ln(M/M_g)}{\sqrt{2} \ln \sigma_g}
            \right)
        \right],
    \f]

    of the geometric mean M_g and the geometric standard deviation sigma_g.
    For a bridge that fails in tension Pitt and Hounslow (2015) give 1.66 and
    1.73 for the point values of the efficiency, 1.92 and 2.37 for its mean
    over a Poiseuille flow, with a strength of 1.35 N/m for calcium oxalate.
    The crystals of a solution that does not grow
    them do not aggregate.

    The growth rate is that of the law of the dictionary growthModel, which
    has to be that of the case, at the size of the pair.

    \table
        Property     | Description                          | Required | Default
        Lstar_sigmaY | Strength of a bridge [N/m]           | yes      |
        Mg           | Geometric mean M_g                   | yes      |
        sigmag       | Geometric standard deviation, above 1 | yes     |
        growthModel  | Dictionary of the growth law         | yes      |
    \endtable

    The dissipation rate, the viscosity and the density can be given as well
    (turbulentShear).

    References
    \verbatim
        "Aggregation of growing crystals in suspension: I. Mumtaz revisited"
        M J Hounslow, E J W Wynn, M Kubo, K Pitt
        Chemical Engineering Science
        Volume 101, Pages 731-743, 2013

        "Aggregation of growing crystals in suspension: II. Poiseuille flow
        crystalliser"
        K Pitt, M J Hounslow
        Chemical Engineering Science
        Volume 122, Pages 384-394, 2015
    \endverbatim

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        frequency           SaffmanTurner;
        C                   0.1667;
        efficiency          Hounslow;
        rho                 1000;

        efficiencyCoeffs
        {
            Lstar_sigmaY    1.35;
            Mg              1.66;
            sigmag          1.73;

            growthModel
            {
                $....growthModel;
            }
        }
    }
    \endverbatim

SourceFiles
    HounslowEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef HounslowEfficiency_H
#define HounslowEfficiency_H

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
                          Class Hounslow Declaration
\*---------------------------------------------------------------------------*/

class Hounslow
:
    public coalescenceEfficiencyKernel
{
    // Private data

        //- Strength of a bridge over its thickness, sigma_Y L^*
        const dimensionedScalar LstarSigmaY_;

        //- Geometric mean of the Mumtaz number
        const scalar Mg_;

        //- Geometric standard deviation of the Mumtaz number
        const scalar sigmag_;

        //- Shear rate and viscosity of the solution
        turbulentShear shear_;

        //- Law of growth
        autoPtr<growthModel> growthModel_;



public:

    //- Runtime type information
    TypeName("Hounslow");


    // Constructors

        //- Construct from components
        Hounslow
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~Hounslow() = default;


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
