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
    Face values of the quantities of a node of the bubbles, interpolated
    with the presence of the node on the two sides of every face. The
    weight of the owner side is the weight of the node there over its
    weight on the two sides (dispersedPhase::presenceShare), so that the
    value on a face is that of the side that holds the node, and the mean of
    the two where both hold it alike. A node entering a cell it is absent
    from then does so with its own velocity, not with the mean of its
    velocity and the one the cell gives a node it does not hold. Its
    pressure response, buoyancy, inertia on the faces and dispersion take
    the same weights, so that the balance of the forces on the node holds
    on every face. On a coupled patch the share is that of the side of this
    processor; on a boundary that is not coupled the value is the patch
    value.

\*---------------------------------------------------------------------------*/

#ifndef presenceInterpolate_H
#define presenceInterpolate_H

#include "surfaceInterpolationScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Quantity of a node interpolated to the faces with the presence share
//  of the owner side
template<class Type>
tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> presenceInterpolate
(
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const surfaceScalarField& share
)
{
    return surfaceInterpolationScheme<Type>::interpolate
    (
        vf,
        tmp<surfaceScalarField>(share)
    );
}


//- The same of a temporary field
template<class Type>
tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> presenceInterpolate
(
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf,
    const surfaceScalarField& share
)
{
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> tsf
    (
        presenceInterpolate(tvf(), share)
    );
    tvf.clear();

    return tsf;
}


//- Flux of a velocity of a node, interpolated with its presence
inline tmp<surfaceScalarField> presenceFlux
(
    const volVectorField& U,
    const surfaceScalarField& share
)
{
    tmp<surfaceScalarField> tphi
    (
        presenceInterpolate(U, share) & U.mesh().Sf()
    );
    tphi.ref().setOriented(true);

    return tphi;
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
