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

Application
    Test-BubbleStress

Description
    Checks the fluid-mediated stress of kineticBubbleFoam on the faces of a
    column, as the momentum equations of the nodes take it, against its
    closed form.

    The column is 40 cells of 1 cm, the volume fraction of the bubbles
    rising by 0.027 a cell from 0.05 at the bottom to the gas alone at the
    top, so that it crosses the band of the blend of the stress, 0.7 to
    0.9. The bubbles are three nodes of air of 1, 2 and 3 mm rising at
    0.15, 0.25 and 0.3 m/s through water at rest, with the stress of
    Panicker et al. (2018), no turbulent dispersion and no bubble pressure.
    The system of the solver is built on it and the first step assembled
    as far as the momentum equations of the nodes.

    - Share: the share of the blend of every cell is that of the linear
      blending, one below 0.7, nil above 0.9; the column has cells of the
      three kinds.
    - S: the stress per unit of G is that of the model of the bubbles in
      the liquid, not nil in the cells whose share is nil.
    - Faces: the flux the stress gives a node on a side of an inner face,
      over the volume fraction of the node times the response of its
      momentum equation on that side, is

          s_f/alpha_f (G'_c S_d d(alpha) + G_c d(S))

      with G and G' of the model on the fraction of the side c, S_d from
      the side holding more of the bubbles, d() the normal gradient times
      the area of the face, alpha_f the mean of the fractions of the two
      sides weighted by them, and s_f the smaller of the shares of the two
      sides (to a relative 1e-10).
    - Free gas: a face with a side whose share is nil carries no stress.
    - Sign: with the share on the face and S and G of the model, the part
      of the flux on the gradient of the fraction has the sign of that
      gradient on every face.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "pimpleControl.H"
#include "IOdictionary.H"
#include "bubbleSystem.H"
#include "PhaseCompressibleTurbulenceModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- G of Panicker et al. (2018) at a volume fraction
scalar G(const scalar alpha)
{
    return
        sqr(alpha)/2 - (7.0/6.0)*pow3(alpha)/3 + 0.5*pow4(alpha)/4;
}


//- Its derivative
scalar dG(const scalar alpha)
{
    return alpha*(1 - (7.0/6.0)*alpha + 0.5*sqr(alpha));
}


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "readGravitationalAcceleration.H"
    #include "readhRef.H"
    #include "gh.H"

    bubbleSystem fluid(mesh, g, gh, ghf, pimple.dict());

    const dispersedPhase& bubbles = fluid.bubbles();
    const interfacialCoefficients& coefficients = fluid.coefficients();

    label nTested = 0;
    label nFailed = 0;

    auto check = [&](const bool passed, const string& what)
    {
        nTested++;

        if (passed)
        {
            Info<< "  passed: " << what.c_str() << endl;
        }
        else
        {
            nFailed++;
            Info<< "  FAILED: " << what.c_str() << endl;
        }
    };


    // The first step, as far as the momentum equations of the nodes
    runTime++;

    fluid.prepareStep();

    if (pimple.loop())
    {
        fluid.correctCoefficients();
        fluid.liquidMomentum();
        fluid.nodeMomenta();
    }

    const scalarField& alpha = bubbles.primitiveField();
    const scalarField& S = coefficients.Spfp().primitiveField();
    const scalarField& share = coefficients.stressShare().primitiveField();


    Info<< nl << "Share" << endl;

    const scalar maxFull = 0.7;
    const scalar maxPart = 0.9;

    label nDispersed = 0;
    label nBand = 0;
    label nFree = 0;
    scalar shareError = 0;

    forAll(alpha, celli)
    {
        const scalar expected =
            1 - min(max((alpha[celli] - maxFull)/(maxPart - maxFull), 0), 1);

        shareError = max(shareError, mag(share[celli] - expected));

        if (expected >= 1)
        {
            nDispersed++;
        }
        else if (expected > 0)
        {
            nBand++;
        }
        else
        {
            nFree++;
        }
    }

    Info<< "    cells of bubbles dispersed " << nDispersed
        << ", in the band " << nBand << ", of free gas " << nFree << nl
        << "    largest error of the share " << shareError << endl;

    check
    (
        nDispersed > 0 && nBand > 1 && nFree > 0,
        "the column has cells below, in and above the band of the blend"
    );
    check(shareError < 1e-12, "the share of the blend of every cell");


    Info<< nl << "S" << endl;

    scalar minFreeS = GREAT;

    forAll(alpha, celli)
    {
        if (share[celli] <= 0)
        {
            minFreeS = min(minFreeS, S[celli]);
        }
    }

    Info<< "    smallest S in the cells whose share is nil " << minFreeS
        << endl;

    check(minFreeS > 0, "S is not nil where the share is");


    Info<< nl << "Faces" << endl;

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const scalarField& magSf = mesh.magSf().primitiveField();
    const scalarField& deltaCoeffs = mesh.deltaCoeffs().primitiveField();
    const scalar residualAlpha = bubbles.residualAlpha().value();

    scalar fluxError = 0;
    scalar fluxScale = 0;
    scalar freeFlux = 0;
    label nCompared = 0;
    label nFreeFaces = 0;
    label nBandFaces = 0;
    bool signKept = true;

    forAll(owner, facei)
    {
        const label own = owner[facei];
        const label nei = neighbour[facei];

        const scalar aOwn = alpha[own];
        const scalar aNei = alpha[nei];

        const scalar shareFace = min(share[own], share[nei]);
        const scalar alphaFace =
            max
            (
                (sqr(aOwn) + sqr(aNei))/max(aOwn + aNei, residualAlpha),
                residualAlpha
            );
        const scalar SDense = aOwn >= aNei ? S[own] : S[nei];

        const scalar dAlpha = (aNei - aOwn)*deltaCoeffs[facei]*magSf[facei];
        const scalar dS = (S[nei] - S[own])*deltaCoeffs[facei]*magSf[facei];

        const scalar expectedOwn =
            shareFace/alphaFace*(dG(aOwn)*SDense*dAlpha + G(aOwn)*dS);
        const scalar expectedNei =
            shareFace/alphaFace*(dG(aNei)*SDense*dAlpha + G(aNei)*dS);

        if (shareFace > 0 && shareFace < 1)
        {
            nBandFaces++;
        }

        if (shareFace <= 0)
        {
            nFreeFaces++;
        }

        for (label nodei = 0; nodei < bubbles.nNodes(); nodei++)
        {
            const scalar mobilityOwn = fluid.alpharAUfOwn(nodei)[facei];
            const scalar mobilityNei = fluid.alpharAUfNei(nodei)[facei];

            if (shareFace <= 0)
            {
                freeFlux =
                    max
                    (
                        freeFlux,
                        max
                        (
                            mag(fluid.phiFOwn(nodei)[facei]),
                            mag(fluid.phiFNei(nodei)[facei])
                        )
                    );
            }

            if (mobilityOwn > VSMALL && mobilityNei > VSMALL)
            {
                nCompared++;

                // The part on the gradient of the fraction, what is left
                // of the flux without the part on the gradient of S
                const scalar onAlpha =
                    fluid.phiFOwn(nodei)[facei]/mobilityOwn
                  - shareFace/alphaFace*G(aOwn)*dS;

                if (onAlpha*dAlpha < -1e-10*mag(expectedOwn*dAlpha))
                {
                    signKept = false;
                }

                fluxScale =
                    max(fluxScale, max(mag(expectedOwn), mag(expectedNei)));

                fluxError =
                    max
                    (
                        fluxError,
                        max
                        (
                            mag
                            (
                                fluid.phiFOwn(nodei)[facei]/mobilityOwn
                              - expectedOwn
                            ),
                            mag
                            (
                                fluid.phiFNei(nodei)[facei]/mobilityNei
                              - expectedNei
                            )
                        )
                    );
            }
        }
    }

    Info<< "    sides compared " << 2*nCompared
        << ", faces in the band " << nBandFaces
        << ", faces of free gas " << nFreeFaces << nl
        << "    largest stress per unit mobility " << fluxScale << nl
        << "    largest error " << fluxError << nl
        << "    largest flux on a face of free gas " << freeFlux << endl;

    check(nCompared > 0 && nBandFaces > 1, "faces to compare");
    check(fluxScale > 0, "the stress acts in the column");
    check
    (
        fluxError < 1e-10*fluxScale,
        "the stress on the two sides of every inner face"
    );
    check
    (
        nFreeFaces > 0 && freeFlux == 0,
        "no stress on a face of a cell whose share is nil"
    );
    check
    (
        signKept,
        "the stress on the gradient of the fraction keeps its sign"
    );


    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nTested << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nTested << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
