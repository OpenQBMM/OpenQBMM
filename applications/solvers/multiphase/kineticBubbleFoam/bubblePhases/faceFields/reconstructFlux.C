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

\*---------------------------------------------------------------------------*/

#include "reconstructFlux.H"
#include "fvcSurfaceIntegrate.H"
#include "wedgeFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::tmp<Foam::volVectorField> Foam::reconstructFlux
(
    const surfaceScalarField& phi
)
{
    const fvMesh& mesh = phi.mesh();

    // The face vectors as their cells see them, on boundary fields that
    // take an assignment (those of mesh.Sf() are sliced, and ignore it)
    surfaceVectorField Sf
    (
        IOobject("Sf", mesh.time().timeName(), mesh),
        mesh.Sf(),
        calculatedFvsPatchVectorField::typeName
    );

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if (isA<wedgeFvPatch>(patch))
        {
            const tensor& T = refCast<const wedgeFvPatch>(patch).faceT();

            Sf.boundaryFieldRef()[patchi] =
                mesh.Sf().boundaryField()[patchi] & T;
        }
    }

    const surfaceVectorField SfHat(Sf/mesh.magSf());

    tmp<volVectorField> tU
    (
        new volVectorField
        (
            IOobject
            (
                "reconstruct(" + phi.name() + ')',
                phi.instance(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            inv(fvc::surfaceSum(SfHat*Sf)) & fvc::surfaceSum(SfHat*phi),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );

    tU.ref().correctBoundaryConditions();

    return tU;
}


Foam::tmp<Foam::volVectorField> Foam::reconstructFlux
(
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei
)
{
    const fvMesh& mesh = phiOwn.mesh();

    surfaceVectorField Sf
    (
        IOobject("Sf", mesh.time().timeName(), mesh),
        mesh.Sf(),
        calculatedFvsPatchVectorField::typeName
    );

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if (isA<wedgeFvPatch>(patch))
        {
            const tensor& T = refCast<const wedgeFvPatch>(patch).faceT();

            Sf.boundaryFieldRef()[patchi] =
                mesh.Sf().boundaryField()[patchi] & T;
        }
    }

    const surfaceVectorField SfHat(Sf/mesh.magSf());

    // The sum over the faces of every cell of the flux of its own side
    vectorField sumPhi(mesh.nCells(), Zero);

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();

    forAll(owner, facei)
    {
        sumPhi[owner[facei]] += SfHat[facei]*phiOwn[facei];
        sumPhi[neighbour[facei]] += SfHat[facei]*phiNei[facei];
    }

    forAll(mesh.boundary(), patchi)
    {
        const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
        const vectorField& SfHatp = SfHat.boundaryField()[patchi];
        const scalarField& phip = phiOwn.boundaryField()[patchi];

        forAll(faceCells, facei)
        {
            sumPhi[faceCells[facei]] += SfHatp[facei]*phip[facei];
        }
    }

    const volTensorField sumSf(fvc::surfaceSum(SfHat*Sf));

    tmp<volVectorField> tU
    (
        new volVectorField
        (
            IOobject
            (
                "reconstruct(" + phiOwn.name() + ')',
                phiOwn.instance(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedVector(phiOwn.dimensions()/dimArea, Zero),
            fvPatchFieldBase::extrapolatedCalculatedType()
        )
    );

    tU.ref().primitiveFieldRef() = inv(sumSf.primitiveField()) & sumPhi;
    tU.ref().correctBoundaryConditions();

    return tU;
}


Foam::tmp<Foam::volVectorField> Foam::reconstructFlux
(
    const tmp<surfaceScalarField>& tphi
)
{
    tmp<volVectorField> tU(reconstructFlux(tphi()));
    tphi.clear();
    return tU;
}


// ************************************************************************* //
