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
    Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam

Description
    Pseudo-turbulence of the phase around a node: the kinetic energy and
    the stress anisotropy of Mehrabadi et al. (2015) and the scalar
    diffusivity of Sun et al. (2016), in the closures of Peng et al. (2019).

    \f[
        \frac{k}{E} = 2 \epsilon_s
          + 2.5 \epsilon_s \epsilon_g^3 \exp(-\epsilon_s Re_m^{1/2}),
        \qquad
        R = 2 \left(b + \frac{I}{3}\right) k,
        \qquad
        b_\parallel = \frac{c_1}{1 + c_2 e^{-c_3 Re_m}}
            \exp\left(-\frac{c_4 \epsilon_s}{1 + c_5 e^{-c_6 Re_m}}\right)
          = -2 b_\perp
    \f]

    with \f$E = |W|^2/2\f$, \f$Re_m = \epsilon_g d |W|/\nu_c\f$, W the slip
    of the node, d its diameter, \f$\nu_c\f$ the viscosity of the phase
    around it, \f$\epsilon_s\f$ the volume fraction of the dispersed phase
    and \f$\epsilon_g = 1 - \epsilon_s\f$; c_1 to c_6 are 0.523, 0.305,
    0.114, 3.511, 1.801 and 0.005. The diffusivity of a scalar, axisymmetric
    about the slip, is the fit of Sun et al. (2016) with its Nusselt number,
    as Peng et al. (2019) write it. Each quantity is carried by the share
    \f$\alpha_i/\epsilon_s\f$ of the node in its phase.

    The fits hold for \f$\epsilon_s \le 0.5\f$, \f$1 \le Re_m < 100\f$ and
    Pr = 0.7, for heavy particles. The diffusivity is evaluated at
    min(Re_m, maxRe) and min(eps_s, 0.5).

    References
    \verbatim
        "Implementation of pseudo-turbulence closures in an Eulerian-Eulerian
        two-fluid model for non-isothermal gas-solid flow"
        C Peng, B Kong, J Zhou, B Sun, A Passalacqua, S Subramaniam, R O Fox
        Chemical Engineering Science
        Volume 207, Pages 663-671, 2019

        "Pseudo-turbulent gas-phase velocity fluctuations in homogeneous
        gas-solid flow: fixed particle assemblies and freely evolving
        suspensions"
        M Mehrabadi, S Tenneti, R Garg, S Subramaniam
        Journal of Fluid Mechanics
        Volume 770, Pages 210-246, 2015

        "Pseudo-turbulent heat flux and average gas-phase conduction during
        gas-solid heat transfer: flow past random fixed particle assemblies"
        B Sun, S Tenneti, S Subramaniam, D L Koch
        Journal of Fluid Mechanics
        Volume 798, Pages 299-349, 2016

        "Modeling average gas-solid heat transfer using particle-resolved
        direct numerical simulation"
        B Sun, S Tenneti, S Subramaniam
        International Journal of Heat and Mass Transfer
        Volume 86, Pages 898-913, 2015
    \endverbatim

Usage
    \verbatim
    pseudoTurbulence
    (
        (gas in water)
        {
            type            Subramaniam;
            maxRe           100;
        }
    );
    \endverbatim

    \table
        Property | Description                              | Required | Default
        maxRe    | Largest Re_m of the diffusivity          | no       | 100
    \endtable

Note
    The fits come from gas-solid flows of heavy particles; at the Reynolds
    numbers of millimetric bubbles the diffusivity, held at maxRe, is up
    to a factor of a few below the trend of the fit.

SourceFiles
    Subramaniam.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSubramaniam_H
#define interfacialTransferSubramaniam_H

#include "pseudoTurbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace pseudoTurbulenceModels
{

/*---------------------------------------------------------------------------*\
                         Class Subramaniam Declaration
\*---------------------------------------------------------------------------*/

class Subramaniam
:
    public pseudoTurbulenceModel
{
    // Private data

        //- Largest Reynolds number at which the diffusivity is evaluated
        const scalar maxRe_;


    // Private Member Functions

        //- The volume fraction of the dispersed phase of the pair
        static tmp<volScalarField> epsS(const orderedPair& pair);

        //- The share of the node among the nodes of its phase
        static tmp<volScalarField> share(const orderedPair& pair);

        //- The Reynolds number of the mean slip of the node
        static tmp<volScalarField> ReM(const orderedPair& pair);

        //- The anisotropy of the stress along the slip
        static tmp<volScalarField> bParallel
        (
            const volScalarField& epsS,
            const volScalarField& ReM
        );

        //- The pseudo-turbulent kinetic energy of the whole phase, per unit
        //  mass, not yet shared
        static tmp<volScalarField> kPhase(const orderedPair& pair);


public:

    //- Runtime type information
    TypeName("Subramaniam");


    // Constructors

        //- Construct from a dictionary and the pair
        Subramaniam(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~Subramaniam();


    // Member Functions

        //- The pseudo-turbulent kinetic energy per unit mass of the phase
        //  around the node, carried by the share of the node
        virtual tmp<volScalarField> k(const orderedPair& pair) const;

        //- The pseudo-turbulent Reynolds stress per unit mass of the phase
        //  around the node, carried by the share of the node
        virtual tmp<volSymmTensorField> K(const orderedPair& pair) const;

        //- The pseudo-turbulent diffusivity of a scalar of given molecular
        //  diffusivity in the phase around the node, carried by the share
        //  of the node
        virtual tmp<volSymmTensorField> alphaPT
        (
            const orderedPair& pair,
            const volScalarField& alphaMolecular
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace pseudoTurbulenceModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
