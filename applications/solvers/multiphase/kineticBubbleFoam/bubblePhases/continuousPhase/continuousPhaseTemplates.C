/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

\*---------------------------------------------------------------------------*/

#include "continuousPhase.H"
#include "fvmDiv.H"
#include "fvcDiv.H"
#include "fvcFlux.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::fvMatrix<Type>> Foam::continuousPhase::convection
(
    const GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    // Each stream with the scheme the case gives the convection on the
    // mass flux of the phase: on a flux of one sign the scheme takes the
    // side the stream leaves, so that two streams that differ carry each
    // its own side's value
    const word name("div(" + alphaRhoPhi_.name() + ',' + f.name() + ')');

    return
        fvm::div(alphaRhoPhiOwn_, f, name)
      + fvm::div(alphaRhoPhiNei_, f, name);
}


template<class Type>
Foam::tmp<Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>>
Foam::continuousPhase::convectionDiv
(
    const GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    const word name("div(" + alphaRhoPhi_.name() + ',' + f.name() + ')');

    return
        fvc::div(alphaRhoPhiOwn_, f, name)
      + fvc::div(alphaRhoPhiNei_, f, name);
}


template<class Type>
Foam::tmp<Foam::GeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::continuousPhase::convectionFlux
(
    const GeometricField<Type, fvPatchField, volMesh>& f
) const
{
    const word name("div(" + alphaRhoPhi_.name() + ',' + f.name() + ')');

    return
        fvc::flux(alphaRhoPhiOwn_, f, name)
      + fvc::flux(alphaRhoPhiNei_, f, name);
}


// ************************************************************************* //
