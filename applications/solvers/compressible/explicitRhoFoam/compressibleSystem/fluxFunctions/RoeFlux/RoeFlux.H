/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::fluxFunctions::Roe

Description
    Face fluxes of the Euler equations by the approximate Riemann solver of
    Roe, in the form of Toro (2009), Section 11.2, with five waves in three
    dimensions and the entropy fix of Harten and Hyman on the acoustic
    waves, Toro (2009), Section 11.4.2.

    The Roe state averages the owner (L) and neighbour (R) states with the
    weights \f$ w_{L,R} = \sqrt{\rho_{L,R}}/(\sqrt{\rho_L} + \sqrt{\rho_R})
    \f$: \f$ \tilde{\rho} = \sqrt{\rho_L \rho_R} \f$, and
    \f$ \tilde{\mathbf{u}} \f$, \f$ \tilde{H} \f$, \f$ \tilde{\gamma} \f$ are
    the weighted means. The linearisation is exact for a perfect gas of
    constant \f$ \gamma \f$ and approximate otherwise, with
    \f$ \tilde{\gamma} \f$ the weighted mean of the two sides. The speed of
    sound of the Roe state is

    \f[
        \tilde{a}^2 = (\tilde{\gamma} - 1)
        \left(\tilde{H}_g - \frac{|\tilde{\mathbf{u}}|^2}{2}\right),
    \f]

    with \f$ \tilde{H}_g \f$ the weighted mean of the total enthalpy of the
    ideal gas, \f$ H_g = \gamma p/((\gamma - 1) \rho) + |\mathbf{u}|^2/2 \f$,
    which does not depend on the reference of the enthalpy \f$ H \f$ of the
    thermophysical model; \f$ \gamma = C_p/C_v \f$ comes from it, and is
    reconstructed on the faces by the scheme \c reconstruct(gamma) of
    fvSchemes, as for HLLC, or by its default. With
    \f$ \tilde{u}_n = \tilde{\mathbf{u}} \cdot \mathbf{n} \f$ and the jumps
    \f$ \Delta(\cdot) = (\cdot)_R - (\cdot)_L \f$, the flux is

    \f[
        \mathbf{F} = \frac{1}{2}\left(\mathbf{F}_L + \mathbf{F}_R\right)
      - \frac{1}{2} \sum_k |\lambda_k| \alpha_k \mathbf{K}_k,
    \f]

    over the waves

    \f[
        \begin{array}{llll}
        \lambda_1 = \tilde{u}_n - \tilde{a}, &
        \alpha_1 = (\Delta p - \tilde{\rho} \tilde{a} \Delta u_n)
            /(2 \tilde{a}^2), &
        \mathbf{K}_1 = (1, \tilde{\mathbf{u}} - \tilde{a} \mathbf{n},
            \tilde{H} - \tilde{u}_n \tilde{a}), \\
        \lambda_2 = \tilde{u}_n, &
        \alpha_2 = \Delta \rho - \Delta p/\tilde{a}^2, &
        \mathbf{K}_2 = (1, \tilde{\mathbf{u}},
            \tilde{H} - \tilde{a}^2/(\tilde{\gamma} - 1)), \\
        \lambda_{3,4} = \tilde{u}_n, &
        \alpha_{3,4} \mathbf{K}_{3,4} = \tilde{\rho}
            (0, \Delta \mathbf{u}_t,
            \tilde{\mathbf{u}} \cdot \Delta \mathbf{u}_t), & \\
        \lambda_5 = \tilde{u}_n + \tilde{a}, &
        \alpha_5 = (\Delta p + \tilde{\rho} \tilde{a} \Delta u_n)
            /(2 \tilde{a}^2), &
        \mathbf{K}_5 = (1, \tilde{\mathbf{u}} + \tilde{a} \mathbf{n},
            \tilde{H} + \tilde{u}_n \tilde{a}),
        \end{array}
    \f]

    where \f$ \Delta \mathbf{u}_t = \Delta \mathbf{u} - \Delta u_n \mathbf{n}
    \f$ is the jump of the tangential velocity carried by the two shear
    waves. \f$ \tilde{H} - \tilde{a}^2/(\tilde{\gamma} - 1) \f$ is
    \f$ |\tilde{\mathbf{u}}|^2/2 \f$ on the reference of \f$ H \f$.

    The entropy fix compares the speed of the wave \f$ u_n - a \f$ on the
    owner state, \f$ \lambda_L \f$, and on the state behind it,
    \f$ \mathbf{U}_L + \alpha_1 \mathbf{K}_1 \f$, \f$ \lambda_R \f$. Where
    \f$ \lambda_L < 0 < \lambda_R \f$ the wave is a transonic rarefaction,
    and where in addition the Roe speed lies between the two,
    \f$ \lambda_L < \lambda_1 < \lambda_R \f$, the flux is
    \f$ \mathbf{F}_L + \bar{\lambda}_1 \alpha_1 \mathbf{K}_1 \f$ with
    \f$ \bar{\lambda}_1 = \lambda_L (\lambda_R - \lambda_1)
    /(\lambda_R - \lambda_L) \f$, which the sum above gives with
    \f$ |\lambda_1| \f$ replaced by \f$ \lambda_1 - 2 \bar{\lambda}_1 \f$,
    positive on that interval. Elsewhere the flux is that of plain Roe. The
    wave \f$ u_n + a \f$ is treated in the same way between the state
    \f$ \mathbf{U}_R - \alpha_5 \mathbf{K}_5 \f$ and the neighbour state.
    Where the intermediate state is unphysical, with a density or pressure
    not positive, the fix is not applied and the flux is that of plain Roe.

    Reference
    \verbatim
        "Riemann Solvers and Numerical Methods for Fluid Dynamics: A
        Practical Introduction"
        E F Toro
        Springer, Third Edition, 2009
    \endverbatim

SourceFiles
    RoeFlux.C

\*---------------------------------------------------------------------------*/

#ifndef RoeFlux_H
#define RoeFlux_H

#include "fluxFunction.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "rhoThermo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fluxFunctions
{

/*---------------------------------------------------------------------------*\
                            Class Roe Declaration
\*---------------------------------------------------------------------------*/

class Roe
:
    public fluxFunction
{
    // Private Data

        //- Thermophysical model, which gives the ratio of specific heats
        const rhoThermo& thermo_;


    // Private Member Functions

        //- Harten-Hyman entropy fix of the acoustic waves, replacing the
        //  moduli lambda1 of u - a and lambda5 of u + a on transonic
        //  rarefactions whose Roe speed lies between the two side speeds;
        //  HTilde is the Roe mean of the ideal-gas enthalpy
        static void entropyFix
        (
            const scalarField& rhoOwn,
            const scalarField& rhoNei,
            const vectorField& UOwn,
            const vectorField& UNei,
            const scalarField& pOwn,
            const scalarField& pNei,
            const scalarField& aOwn,
            const scalarField& aNei,
            const vectorField& normal,
            const scalarField& gammaTilde,
            const vectorField& UTilde,
            const scalarField& HTilde,
            const scalarField& aTilde,
            const scalarField& alpha1,
            const scalarField& alpha5,
            scalarField& lambda1,
            scalarField& lambda5
        );


public:

    //- Runtime type information
    TypeName("Roe");

    //- Construct from the mesh
    Roe(const fvMesh& mesh);


    //- Destructor
    virtual ~Roe();


    // Public Functions

        //- Update fluxes
        virtual void updateFluxes
        (
            surfaceScalarField& massFlux,
            surfaceVectorField& momentumFlux,
            surfaceScalarField& energyFlux,
            const volScalarField& rho,
            const volVectorField& U,
            const volScalarField& H,
            const volScalarField& p,
            const volScalarField& a
        );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam
} // End namespace fluxFunctions

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
