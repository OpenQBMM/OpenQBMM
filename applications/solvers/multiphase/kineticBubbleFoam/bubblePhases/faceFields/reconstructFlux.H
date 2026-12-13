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
    The velocity of the cells from the volume fluxes of their faces, as
    fvc::reconstruct,
    \f[
        \mathbf{U}_c = \Big(\sum_f \mathbf{n}_f \mathbf{S}_f\Big)^{-1}
        \cdot \sum_f \mathbf{n}_f \phi_f,
    \f]
    consistent on wedge patches.

    The flux of a wedge face is that of the velocity of its cell rotated
    onto the face,
    \f$ \phi_f = (\mathbf{T}_f \cdot \mathbf{U}_c) \cdot \mathbf{S}_f \f$,
    with \f$ \mathbf{T}_f \f$ the faceT of the patch.
    Taken against \f$ \mathbf{S}_f \f$, as fvc::reconstruct takes it, a
    velocity across the wedge comes back divided by the cosine of half the
    wedge angle, an error that grows at every step where the velocity is
    rebuilt from its fluxes. Against the face vector rotated back into the
    frame of its cell, \f$ \mathbf{S}_f \cdot \mathbf{T}_f \f$, the velocity
    of a cell is recovered exactly; on every other face the reconstruction
    is that of fvc::reconstruct.

\*---------------------------------------------------------------------------*/

#ifndef reconstructFlux_H
#define reconstructFlux_H

#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Velocity of the cells from the volume fluxes of their faces,
//  consistent on wedge patches
tmp<volVectorField> reconstructFlux(const surfaceScalarField& phi);

//- The same from a temporary flux
tmp<volVectorField> reconstructFlux(const tmp<surfaceScalarField>& tphi);

//- Velocity of the cells from face fluxes with one value per side, the
//  kinetic flux of a node: every cell takes the flux of its own side, the
//  inner side on the boundary
tmp<volVectorField> reconstructFlux
(
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei
);

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
