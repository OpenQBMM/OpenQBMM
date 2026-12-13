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
    Foam::populationBalanceSubModels::LuoSvendsenBreakup

Description
    Binary breakup of a drop or a bubble of diameter d by the eddies of the
    inertial subrange (Luo and Svendsen 1996), shared by the breakup kernel
    and the daughter distribution LuoSvendsen. The rate of breakup into the
    volume fractions f and 1 - f, per parent and per unit f, is (Eq. 27)
    \f[
        \frac{\omega(d, f)}{1 - \alpha_d} =
            C_4 \left(\frac{\varepsilon}{d^2}\right)^{1/3}
            \int_{\xi_{min}}^{1} \frac{(1 + \xi)^2}{\xi^{11/3}}
            \exp\left(- \frac{c_f B}{\xi^{11/3}}\right) \mathrm{d}\xi,
        \qquad
        K_b = \frac{1}{2} \int_0^1 \omega \, \mathrm{d}f,
        \qquad
        h = \frac{2 \, \omega}{\int_0^1 \omega \, \mathrm{d}f},
    \f]
    with \f$ B = 12 \sigma/(\beta \rho_c \varepsilon^{2/3} d^{5/3}) \f$,
    \f$ c_f = f^{2/3} + (1 - f)^{2/3} - 1 \f$ and
    \f$ \xi_{min} = C_\eta (\nu_c^3/\varepsilon)^{1/4}/d \f$; \f$ \xi \f$
    is the size of an eddy over d, \f$ \varepsilon \f$, \f$ \rho_c \f$ and
    \f$ \nu_c \f$ the dissipation rate, density and viscosity of the
    continuous phase, \f$ \sigma \f$ the surface tension, \f$ \alpha_d \f$
    the volume fraction of the dispersed phase; K_b is the frequency (Eq.
    28), h the number of daughters of fraction f (Eq. 29). A parent with
    \f$ \xi_{min} \ge 1 \f$ does not break. The integrals are taken by
    Gauss-Legendre quadrature.

    Reference
    \verbatim
        "Theoretical model for drop and bubble breakup in turbulent
        dispersions"
        H Luo, H F Svendsen
        AIChE Journal
        Volume 42, Issue 5, Pages 1225-1233, 1996
    \endverbatim

Usage
    \table
        Property        | Description                   | Required | Default
        continuousPhase | Continuous phase              | no       | none
        sigma           | Surface tension [N/m]         | yes      |
        C4              | Coefficient \f$ C_4 \f$       | no       | 0.923
        beta            | Coefficient \f$ \beta \f$     | no       | 2.05
        minEddyRatio    | Coefficient \f$ C_\eta \f$    | no       | 11.4
        nFractionNodes  | Nodes of the integral over f  | no       | 20
        nEddySizeNodes  | Nodes of the integral over xi | no       | 20
    \endtable

    An entry missing from the dictionary is read from the dictionaries
    enclosing it, so that a daughter distribution takes the entries of its
    breakup kernel.

SourceFiles
    LuoSvendsenBreakup.C

\*---------------------------------------------------------------------------*/

#ifndef LuoSvendsenBreakup_H
#define LuoSvendsenBreakup_H

#include "volFields.H"
#include "dimensionedTypes.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                     Class LuoSvendsenBreakup Declaration
\*---------------------------------------------------------------------------*/

class LuoSvendsenBreakup
{
public:

    //- The quadrature of the breakup of a parent
    struct parent
    {
        //- Cell of the parent
        label celli;

        //- Diameter of the parent [m]
        scalar d;

        //- Integral of the integral over xi on f from 0 to 1/2 [-], the
        //  frequency over C4 (epsilon/d^2)^(1/3)
        scalar integral;

        //- Volume fractions of the nodes, on (0, 1/2]
        scalarList f;

        //- Share of each node in the breakups of the parent, summing to one
        scalarList weight;
    };


private:

    // Private data

        //- Mesh
        const fvMesh& mesh_;

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Surface tension
        const dimensionedScalar sigma_;

        //- Coefficient C4
        const scalar C4_;

        //- Coefficient of the velocity of an eddy
        const scalar beta_;

        //- Smallest eddy of the inertial subrange over the Kolmogorov length
        const scalar minEddyRatio_;

        //- Gauss-Legendre nodes of the integral over f, on [0, 1]
        scalarList fractionNodes_;

        //- Gauss-Legendre weights of the integral over f, on [0, 1]
        scalarList fractionWeights_;

        //- Gauss-Legendre nodes of the integral over ln(xi), on [0, 1]
        scalarList eddyNodes_;

        //- Gauss-Legendre weights of the integral over ln(xi), on [0, 1]
        scalarList eddyWeights_;

        //- Turbulent dissipation rate of the continuous phase
        volScalarField epsilonc_;

        //- Density of the continuous phase
        volScalarField rhoc_;

        //- Kinematic viscosity of the continuous phase
        volScalarField nuc_;

        //- Parents of the last cell evaluated
        mutable DynamicList<parent> parents_;


    // Private Member Functions

        //- Gauss-Legendre nodes and weights of n points on [0, 1]
        static void GaussLegendre
        (
            const label n,
            scalarList& nodes,
            scalarList& weights
        );

        //- Number of nodes of a quadrature, read from the dictionaries
        static label nNodes
        (
            const dictionary& dict,
            const word& keyword
        );

        //- Compute the quadrature of a parent
        void evaluate(parent& p) const;


public:

    // Static data

        //- Exponent below which the exponential factor of an integrand is
        //  left out, relative to its largest value
        static const scalar cutExponent;

        //- Most parents kept for a cell
        static const label maxParents;


    // Constructors

        //- Construct from a dictionary and the mesh
        LuoSvendsenBreakup(const dictionary& dict, const fvMesh& mesh);

        //- Disallow default bitwise copy construct
        LuoSvendsenBreakup(const LuoSvendsenBreakup&) = delete;


    //- Destructor
    ~LuoSvendsenBreakup() = default;


    // Member Functions

        //- Name of the continuous phase
        const word& continuousPhase() const
        {
            return continuousPhase_;
        }

        //- Take the fields of the continuous phase of the step
        void update();

        //- Increase coefficient of the surface area, c_f [-]
        static scalar cf(const scalar f);

        //- Integral over xi from xiMin to 1 of
        //  (1 + xi)^2 xi^(-11/3) exp(-b xi^(-11/3)) [-]
        scalar eddyIntegral(const scalar b, const scalar xiMin) const;

        //- The coefficient B of c_f in the exponent of a parent [-]
        scalar B(const scalar d, const label celli) const;

        //- Smallest eddy of the inertial subrange over the diameter of a
        //  parent [-]
        scalar xiMin(const scalar d, const label celli) const;

        //- Specific rate of breakup of a parent into the volume fractions
        //  f and 1 - f, per unit f, omega(d, f)/(1 - alpha_d) [1/s]
        scalar fractionRate
        (
            const scalar f,
            const scalar d,
            const label celli
        ) const;

        //- The quadrature of the breakup of a parent
        const parent& breakup(const scalar d, const label celli) const;

        //- Specific breakup rate of a parent, the frequency K_b over the
        //  volume fraction of the continuous phase [1/s]
        scalar specificRate(const scalar d, const label celli) const;

        //- Moment of the volume fraction of the daughters of a parent,
        //  the integral of f^p beta(f) over f from 0 to 1 [-]
        scalar daughterMoment
        (
            const scalar p,
            const scalar d,
            const label celli
        ) const;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const LuoSvendsenBreakup&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
