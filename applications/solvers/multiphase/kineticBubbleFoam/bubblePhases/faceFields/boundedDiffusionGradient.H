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

InNamespace
    Foam

Description
    The face gradient of a field after a backward-Euler step of its
    diffusion,
    \f[
        \frac{\psi - \psi^0}{\Delta t} = \nabla \cdot (\Gamma \nabla \psi),
    \f]
    bounded on any mesh once its correctors converge: psi stays within the
    range of psi^0.

    The flux of a face is the two-point flux and its non-orthogonal
    correction, limited by one factor per face,
    \f[
        F_f = U_f + \lambda_f A_f, \qquad
        U_f = \Gamma_f |\mathbf{S}_f|
              \frac{\psi_N - \psi_P}{\mathbf{n} \cdot \mathbf{d}}, \qquad
        A_f = \Gamma_f |\mathbf{S}_f| \mathbf{k}_f \cdot (\nabla \psi)_f,
    \f]
    with \f$ \mathbf{k}_f \f$ the correction vector of the face. The factor
    \f$ \lambda_f \f$ keeps the correction into a cell below its two-point
    inflow, and likewise out of it, which satisfies the discrete maximum
    principle of Kuzmin et al. (2009). The correction is a source lagged by
    one corrector; on an orthogonal mesh it is nil and no corrector is made.
    The gradient returned, times the face area, is the flux of the last
    solve over \f$ \Gamma_f \f$.

    limitedFaceGradient is the same limited gradient of a field, with no
    step, for an explicit flux; a forward-Euler step with it makes no
    extremum while the diffusion number is under one half.

    Reference
    \verbatim
        "A constrained finite element method satisfying the discrete
        maximum principle for anisotropic diffusion problems"
        D Kuzmin, M J Shashkov, D Svyatskiy
        Journal of Computational Physics
        Volume 228, Pages 3448-3463, 2009
    \endverbatim

SourceFiles
    boundedDiffusionGradient.C

\*---------------------------------------------------------------------------*/

#ifndef boundedDiffusionGradient_H
#define boundedDiffusionGradient_H

#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Face gradient, times the face area, of psi after a bounded
//  backward-Euler step of its diffusion by Gamma; psi holds psi^0 on entry
//  and the field after the step on return
tmp<surfaceScalarField> boundedDiffusionGradient
(
    volScalarField& psi,
    // Not negative, nil on the boundary that is not coupled
    const surfaceScalarField& Gamma,
    const dimensionedScalar& deltaT,
    const dictionary& solverDict,
    // Correctors of the non-orthogonal correction at most, zero for the
    // two-point flux alone
    const label nCorrectors,
    // Change of psi between correctors below which they stop
    const scalar tolerance
);

//- Face gradient of psi, times the face area, for the explicit flux Gamma
//  times it: the two-point gradient and its limited non-orthogonal
//  correction, nil on the boundary that is not coupled
tmp<surfaceScalarField> limitedFaceGradient
(
    const volScalarField& psi,
    const surfaceScalarField& Gamma
);

//- Whether the non-orthogonal correction of the face gradient is nil on
//  the mesh, its correction vectors at round-off
bool nonOrthogonalCorrectionNil(const fvMesh& mesh);

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
