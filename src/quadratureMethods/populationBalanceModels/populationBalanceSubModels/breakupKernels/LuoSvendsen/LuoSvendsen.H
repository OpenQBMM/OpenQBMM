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
    Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen

Description
    Breakup frequency of drops and bubbles by the eddies of the inertial
    subrange of a turbulent continuous phase, after Luo and Svendsen (1996),
    Eq. 27 and 28:
    \f[
        K_b(d) = \frac{1}{2} \int_0^1 \omega(d, f) \, \mathrm{d}f
    \f]
    \f[
        \omega(d, f) = C_4 (1 - \alpha_d)
            \left(\frac{\varepsilon}{d^2}\right)^{1/3}
            \int_{\xi_{min}}^{1}
            \frac{(1 + \xi)^2}{\xi^{11/3}}
            \exp\left(
              - \frac{12 c_f \sigma}
                     {\beta \rho_c \varepsilon^{2/3} d^{5/3} \xi^{11/3}}
            \right)
            \mathrm{d}\xi
    \f]
    the rate of breakup of a parent of diameter d into the volume fractions
    f and 1 - f, with \f$ c_f = f^{2/3} + (1 - f)^{2/3} - 1 \f$ and
    \f$ \xi_{min} = C_\eta (\nu_c^3/\varepsilon)^{1/4}/d \f$; the factor
    1/2 counts each breakup once. The model, its variables and the
    quadrature of the integrals are those of LuoSvendsenBreakup. The
    daughter distribution of the model is the daughter distribution
    LuoSvendsen.

    The kernel is written on the diameter of a particle, which a node of
    the quadrature gives (nodeKb) whether its size is a length, a volume or
    a mass with its density. \f$ 1 - \alpha_d \f$ is the volume fraction of
    the continuous phase, alpha.\<continuousPhase\>, where that field exists,
    and one otherwise. Where the continuous phase does not dissipate, or the
    particle is smaller than the smallest eddy of the inertial subrange,
    \f$ \xi_{min} \ge 1 \f$, the frequency is zero. Cb of breakupKernel is
    not used.

    Reference
    \verbatim
        "Theoretical model for drop and bubble breakup in turbulent
        dispersions"
        H Luo, H F Svendsen
        AIChE Journal
        Volume 42, Issue 5, Pages 1225-1233, 1996
    \endverbatim

Usage
    \verbatim
    breakupKernel
    {
        breakupKernel       LuoSvendsen;
        continuousPhase     water;
        sigma               0.072;
        C4                  0.923;
        beta                2.05;
        minEddyRatio        11.4;
        nFractionNodes      20;
        nEddySizeNodes      20;

        daughterDistribution
        {
            daughterDistribution LuoSvendsen;
        }
    }
    \endverbatim

    \table
        Property        | Description                   | Required | Default
        continuousPhase | Continuous phase              | no       | none
        sigma           | Surface tension [N/m]         | yes      |
        C4              | Coefficient \f$ C_4 \f$       | no       | 0.923
        beta            | Coefficient \f$ \beta \f$     | no       | 2.05
        minEddyRatio    | \f$ \lambda_{min}/\eta \f$    | no       | 11.4
        nFractionNodes  | Nodes of the integral over f  | no       | 20
        nEddySizeNodes  | Nodes of the integral over xi | no       | 20
    \endtable

    The defaults are those of the paper: \f$ C_4 \f$ of its Eq. 18,
    \f$ \beta = 8 \bar{\beta}/(3\pi) \f$ with \f$ \bar{\beta} = 2.41 \f$ of
    its Eq. 12, both for a Kolmogorov constant of 1.5, and the smallest
    eddy of the inertial subrange at the lower end, 11.4, of the range of
    \f$ \lambda_{min}/\eta \f$ it gives, 11.4 to 31.4.

See also
    Foam::populationBalanceSubModels::LuoSvendsenBreakup
    Foam::populationBalanceSubModels::daughterDistributions::
        LuoSvendsenDaughterDistribution

SourceFiles
    LuoSvendsen.C

\*---------------------------------------------------------------------------*/

#ifndef LuoSvendsen_H
#define LuoSvendsen_H

#include "breakupKernel.H"
#include "LuoSvendsenBreakup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{

/*---------------------------------------------------------------------------*\
                         Class LuoSvendsen Declaration
\*---------------------------------------------------------------------------*/

class LuoSvendsen
:
    public breakupKernel
{
    // Private data

        //- The breakup model
        LuoSvendsenBreakup breakup_;

        //- Volume fraction of the continuous phase, where it has one
        const volScalarField* alphacPtr_;


public:

    //- Runtime type information
    TypeName("LuoSvendsen");


    // Constructors

        //- Construct from components
        LuoSvendsen
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~LuoSvendsen();


    // Member Functions

        //- Take the properties of the continuous phase of the step, and
        //  update the daughter distribution
        virtual void preUpdate();

        //- A fatal error: the kernel needs the diameter of a particle,
        //  which nodeKb takes
        virtual scalar Kb
        (
            const scalar& abscissa,
            const label celli,
            const label environment = 0
        ) const;

        //- The breakup frequency of a particle of diameter d [1/s]
        virtual scalar nodeKb
        (
            const scalar& abscissa,
            const scalar& d,
            const scalar& rho,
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
