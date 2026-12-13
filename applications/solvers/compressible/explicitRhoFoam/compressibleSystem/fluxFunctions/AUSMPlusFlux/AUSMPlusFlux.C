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

\*---------------------------------------------------------------------------*/

#include "AUSMPlusFlux.H"
#include "surfaceInterpolate.H"
#include "fvc.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fluxFunctions
{
    defineTypeNameAndDebug(AUSMPlus, 0);
    addToRunTimeSelectionTable(fluxFunction, AUSMPlus, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fluxFunctions::AUSMPlus::AUSMPlus(const fvMesh& mesh)
:
    fluxFunction(mesh),
    alpha_(3.0/16.0),
    beta_(1.0/8.0)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fluxFunctions::AUSMPlus::~AUSMPlus()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fluxFunctions::AUSMPlus::updateFluxes
(
    surfaceScalarField& massFlux,
    surfaceVectorField& momentumFlux,
    surfaceScalarField& energyFlux,
    const volScalarField& rho,
    const volVectorField& U,
    const volScalarField& H,
    const volScalarField& p,
    const volScalarField& a
)
{
    surfaceVectorField normal(mesh_.Sf()/mesh_.magSf());
    normal.setOriented(false);

    surfaceScalarField rhoOwn
    (
        fvc::interpolate(rho, own_, schemeName(rho.name()))
    );

    surfaceScalarField rhoNei
    (
        fvc::interpolate(rho, nei_, schemeName(rho.name()))
    );

    surfaceVectorField UOwn(fvc::interpolate(U, own_, schemeName(U.name())));
    surfaceVectorField UNei(fvc::interpolate(U, nei_, schemeName(U.name())));

    surfaceScalarField HOwn(fvc::interpolate(H, own_, schemeName(H.name())));
    surfaceScalarField HNei(fvc::interpolate(H, nei_, schemeName(H.name())));

    surfaceScalarField pOwn(fvc::interpolate(p, own_, schemeName(p.name())));
    surfaceScalarField pNei(fvc::interpolate(p, nei_, schemeName(p.name())));

    surfaceScalarField aOwn
    (
        fvc::interpolate(a, own_, schemeName(a.name()))
    );

    surfaceScalarField aNei
    (
        fvc::interpolate(a, nei_, schemeName(a.name()))
    );

    // Speed of sound of the interface, common to the two sides
    surfaceScalarField a12("a12", sqrt(aOwn*aNei));

    // Mach numbers normal to the face on the speed of sound of the interface
    surfaceScalarField MaOwn("MaOwn", (UOwn & normal)/a12);
    surfaceScalarField MaNei("MaNei", (UNei & normal)/a12);

    // Subsonic and supersonic sides
    surfaceScalarField subOwn(neg(mag(MaOwn) - 1.0));
    surfaceScalarField subNei(neg(mag(MaNei) - 1.0));

    // Split Mach numbers of fourth degree, M+ of the owner and M- of the
    // neighbour
    surfaceScalarField MaPlus
    (
        "MaPlus",
        subOwn
       *(
            0.25*sqr(MaOwn + 1.0)
          + beta_*sqr(sqr(MaOwn) - 1.0)
        )
      + (1.0 - subOwn)*0.5*(MaOwn + mag(MaOwn))
    );

    surfaceScalarField MaMinus
    (
        "MaMinus",
        subNei
       *(
          - 0.25*sqr(MaNei - 1.0)
          - beta_*sqr(sqr(MaNei) - 1.0)
        )
      + (1.0 - subNei)*0.5*(MaNei - mag(MaNei))
    );

    // Mach number of the interface and its positive and negative parts
    surfaceScalarField Ma12("Ma12", MaPlus + MaMinus);
    surfaceScalarField Ma12Plus("Ma12Plus", 0.5*(Ma12 + mag(Ma12)));
    surfaceScalarField Ma12Minus("Ma12Minus", 0.5*(Ma12 - mag(Ma12)));

    // Split pressures of fifth degree, P+ of the owner and P- of the
    // neighbour
    surfaceScalarField pPlus
    (
        "pPlus",
        subOwn
       *(
            0.25*sqr(MaOwn + 1.0)*(2.0 - MaOwn)
          + alpha_*MaOwn*sqr(sqr(MaOwn) - 1.0)
        )
      + (1.0 - subOwn)*pos0(MaOwn)
    );

    surfaceScalarField pMinus
    (
        "pMinus",
        subNei
       *(
            0.25*sqr(MaNei - 1.0)*(2.0 + MaNei)
          - alpha_*MaNei*sqr(sqr(MaNei) - 1.0)
        )
      + (1.0 - subNei)*neg(MaNei)
    );

    surfaceScalarField p12("p12", pPlus*pOwn + pMinus*pNei);

    // Mass flux per unit area from each side
    surfaceScalarField rhoaMaOwn(a12*Ma12Plus*rhoOwn);
    surfaceScalarField rhoaMaNei(a12*Ma12Minus*rhoNei);

    massFlux = mesh_.magSf()*(rhoaMaOwn + rhoaMaNei);
    massFlux.setOriented(true);

    surfaceVectorField p12TimesNormal(p12*normal);
    p12TimesNormal.setOriented(false);

    momentumFlux =
        mesh_.magSf()
       *(
            rhoaMaOwn*UOwn
          + rhoaMaNei*UNei
          + p12TimesNormal
        );

    momentumFlux.setOriented(true);

    energyFlux = mesh_.magSf()*(rhoaMaOwn*HOwn + rhoaMaNei*HNei);
    energyFlux.setOriented(true);
}


// ************************************************************************* //
