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

#include "RoeFlux.H"
#include "surfaceInterpolate.H"
#include "fvc.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fluxFunctions
{
    defineTypeNameAndDebug(Roe, 0);
    addToRunTimeSelectionTable(fluxFunction, Roe, dictionary);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fluxFunctions::Roe::entropyFix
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
)
{
    forAll(lambda1, facei)
    {
        const vector& n = normal[facei];
        const scalar gm1 = gammaTilde[facei] - 1.0;
        const scalar UnTilde = UTilde[facei] & n;

        // Wave u - a: speeds of the owner state and of the state behind the
        // wave, U_L + alpha1 K1
        {
            const scalar lambdaTilde = UnTilde - aTilde[facei];

            const scalar rhoStar = rhoOwn[facei] + alpha1[facei];

            const vector rhoUStar =
                rhoOwn[facei]*UOwn[facei]
              + alpha1[facei]*(UTilde[facei] - aTilde[facei]*n);

            const scalar rhoEStar =
                pOwn[facei]/gm1 + 0.5*rhoOwn[facei]*magSqr(UOwn[facei])
              + alpha1[facei]*(HTilde[facei] - UnTilde*aTilde[facei]);

            const scalar pStar =
                gm1*(rhoEStar - 0.5*magSqr(rhoUStar)/max(rhoStar, VSMALL));

            // Where the linearisation gives an unphysical intermediate state
            // the fix is not applied, and the flux is that of plain Roe
            if (rhoStar > 0 && pStar > 0)
            {
                const scalar lambdaL = (UOwn[facei] & n) - aOwn[facei];

                const scalar lambdaR =
                    (rhoUStar & n)/rhoStar
                  - sqrt(gammaTilde[facei]*pStar/rhoStar);

                // Transonic rarefaction with the Roe speed between the two
                // side speeds, where the replaced modulus is not negative
                if
                (
                    lambdaL < 0 && lambdaR > 0
                 && lambdaL < lambdaTilde && lambdaTilde < lambdaR
                )
                {
                    lambda1[facei] =
                        lambdaTilde
                      - 2.0*lambdaL*(lambdaR - lambdaTilde)
                       /(lambdaR - lambdaL);
                }
            }
        }

        // Wave u + a: speeds of the state ahead of the wave, U_R - alpha5 K5,
        // and of the neighbour state
        {
            const scalar lambdaTilde = UnTilde + aTilde[facei];

            const scalar rhoStar = rhoNei[facei] - alpha5[facei];

            const vector rhoUStar =
                rhoNei[facei]*UNei[facei]
              - alpha5[facei]*(UTilde[facei] + aTilde[facei]*n);

            const scalar rhoEStar =
                pNei[facei]/gm1 + 0.5*rhoNei[facei]*magSqr(UNei[facei])
              - alpha5[facei]*(HTilde[facei] + UnTilde*aTilde[facei]);

            const scalar pStar =
                gm1*(rhoEStar - 0.5*magSqr(rhoUStar)/max(rhoStar, VSMALL));

            if (rhoStar > 0 && pStar > 0)
            {
                const scalar lambdaL =
                    (rhoUStar & n)/rhoStar
                  + sqrt(gammaTilde[facei]*pStar/rhoStar);

                const scalar lambdaR = (UNei[facei] & n) + aNei[facei];

                if
                (
                    lambdaL < 0 && lambdaR > 0
                 && lambdaL < lambdaTilde && lambdaTilde < lambdaR
                )
                {
                    lambda5[facei] =
                        2.0*lambdaR*(lambdaTilde - lambdaL)
                       /(lambdaR - lambdaL)
                      - lambdaTilde;
                }
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fluxFunctions::Roe::Roe(const fvMesh& mesh)
:
    fluxFunction(mesh),
    thermo_
    (
        mesh.lookupObject<rhoThermo>("thermophysicalProperties")
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fluxFunctions::Roe::~Roe()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fluxFunctions::Roe::updateFluxes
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

    volScalarField gamma("gamma", thermo_.gamma());

    surfaceScalarField gammaOwn
    (
        fvc::interpolate(gamma, own_, schemeName(gamma.name()))
    );

    surfaceScalarField gammaNei
    (
        fvc::interpolate(gamma, nei_, schemeName(gamma.name()))
    );

    // Roe averages, weighted by the square root of the density
    surfaceScalarField sqrtRhoOwn(sqrt(rhoOwn));
    surfaceScalarField sqrtRhoNei(sqrt(rhoNei));
    surfaceScalarField wOwn(sqrtRhoOwn/(sqrtRhoOwn + sqrtRhoNei));
    surfaceScalarField wNei(1.0 - wOwn);

    surfaceScalarField rhoTilde("rhoTilde", sqrtRhoOwn*sqrtRhoNei);
    surfaceVectorField UTilde("UTilde", wOwn*UOwn + wNei*UNei);
    surfaceScalarField HTilde("HTilde", wOwn*HOwn + wNei*HNei);
    surfaceScalarField gammaTilde("gammaTilde", wOwn*gammaOwn + wNei*gammaNei);
    surfaceScalarField UnTilde("UnTilde", UTilde & normal);

    // Roe average of the total enthalpy of the ideal gas, which has no
    // reference, and the speed of sound of the Roe state
    surfaceScalarField HgTilde
    (
        "HgTilde",
        wOwn
       *(
            gammaOwn/(gammaOwn - 1.0)*pOwn/rhoOwn
          + 0.5*magSqr(UOwn)
        )
      + wNei
       *(
            gammaNei/(gammaNei - 1.0)*pNei/rhoNei
          + 0.5*magSqr(UNei)
        )
    );

    surfaceScalarField aTilde
    (
        "aTilde",
        sqrt((gammaTilde - 1.0)*(HgTilde - 0.5*magSqr(UTilde)))
    );

    // Jumps across the face
    surfaceScalarField deltaRho(rhoNei - rhoOwn);
    surfaceVectorField deltaU(UNei - UOwn);
    surfaceScalarField deltaUn(deltaU & normal);
    surfaceScalarField deltaP(pNei - pOwn);

    // Jump of the velocity tangential to the face
    surfaceVectorField deltaUnTimesNormal(deltaUn*normal);
    deltaUnTimesNormal.setOriented(false);
    surfaceVectorField deltaUt(deltaU - deltaUnTimesNormal);

    // Strengths of the acoustic waves u - a and u + a and of the entropy
    // wave; the shear waves have strength rhoTilde deltaUt
    surfaceScalarField alpha1
    (
        "alpha1",
        (deltaP - rhoTilde*aTilde*deltaUn)/(2.0*sqr(aTilde))
    );

    surfaceScalarField alpha2("alpha2", deltaRho - deltaP/sqr(aTilde));

    surfaceScalarField alpha5
    (
        "alpha5",
        (deltaP + rhoTilde*aTilde*deltaUn)/(2.0*sqr(aTilde))
    );

    // Moduli of the eigenvalues
    surfaceScalarField lambda1("lambda1", mag(UnTilde - aTilde));
    surfaceScalarField lambda2("lambda2", mag(UnTilde));
    surfaceScalarField lambda5("lambda5", mag(UnTilde + aTilde));

    // Entropy fix of the acoustic waves, on the internal faces and on the
    // faces of the boundary
    entropyFix
    (
        rhoOwn, rhoNei, UOwn, UNei, pOwn, pNei, aOwn, aNei, normal,
        gammaTilde, UTilde, HgTilde, aTilde, alpha1, alpha5,
        lambda1.primitiveFieldRef(), lambda5.primitiveFieldRef()
    );

    forAll(lambda1.boundaryField(), patchi)
    {
        entropyFix
        (
            rhoOwn.boundaryField()[patchi],
            rhoNei.boundaryField()[patchi],
            UOwn.boundaryField()[patchi],
            UNei.boundaryField()[patchi],
            pOwn.boundaryField()[patchi],
            pNei.boundaryField()[patchi],
            aOwn.boundaryField()[patchi],
            aNei.boundaryField()[patchi],
            normal.boundaryField()[patchi],
            gammaTilde.boundaryField()[patchi],
            UTilde.boundaryField()[patchi],
            HgTilde.boundaryField()[patchi],
            aTilde.boundaryField()[patchi],
            alpha1.boundaryField()[patchi],
            alpha5.boundaryField()[patchi],
            lambda1.boundaryFieldRef()[patchi],
            lambda5.boundaryFieldRef()[patchi]
        );
    }

    // Wave terms, sum over the waves of |lambda| alpha K
    surfaceScalarField lambdaAlpha1(lambda1*alpha1);
    surfaceScalarField lambdaAlpha2(lambda2*alpha2);
    surfaceScalarField lambdaAlpha5(lambda5*alpha5);

    surfaceVectorField aTildeTimesNormal(aTilde*normal);
    aTildeTimesNormal.setOriented(false);

    surfaceScalarField waveMass(lambdaAlpha1 + lambdaAlpha2 + lambdaAlpha5);

    surfaceVectorField waveMomentum
    (
        lambdaAlpha1*(UTilde - aTildeTimesNormal)
      + lambdaAlpha2*UTilde
      + lambda2*rhoTilde*deltaUt
      + lambdaAlpha5*(UTilde + aTildeTimesNormal)
    );

    // The energy components in the enthalpy H of the thermophysical model;
    // HTilde - aTilde^2/(gamma - 1) is |UTilde|^2/2 on the reference of H
    surfaceScalarField waveEnergy
    (
        lambdaAlpha1*(HTilde - UnTilde*aTilde)
      + lambdaAlpha2*(HTilde - sqr(aTilde)/(gammaTilde - 1.0))
      + lambda2*rhoTilde*(UTilde & deltaUt)
      + lambdaAlpha5*(HTilde + UnTilde*aTilde)
    );

    // Euler fluxes of the two sides
    surfaceScalarField massFluxOwn(rhoOwn*(UOwn & normal));
    surfaceScalarField massFluxNei(rhoNei*(UNei & normal));

    surfaceVectorField pOwnTimesNormal(pOwn*normal);
    pOwnTimesNormal.setOriented(false);

    surfaceVectorField pNeiTimesNormal(pNei*normal);
    pNeiTimesNormal.setOriented(false);

    massFlux = 0.5*mesh_.magSf()*(massFluxOwn + massFluxNei - waveMass);
    massFlux.setOriented(true);

    momentumFlux =
        0.5*mesh_.magSf()
       *(
            massFluxOwn*UOwn + pOwnTimesNormal
          + massFluxNei*UNei + pNeiTimesNormal
          - waveMomentum
        );

    momentumFlux.setOriented(true);

    energyFlux =
        0.5*mesh_.magSf()
       *(
            massFluxOwn*HOwn
          + massFluxNei*HNei
          - waveEnergy
        );

    energyFlux.setOriented(true);
}


// ************************************************************************* //
