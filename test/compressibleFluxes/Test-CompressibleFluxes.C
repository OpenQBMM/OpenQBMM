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
    Test-CompressibleFluxes

Description
    Checks the flux functions of explicitRhoFoam (AUSM, AUSMPlus, Roe and
    HLLC) on the face between the two cells of a box whose normal is along
    no axis, with the owner state in one cell and the neighbour state in the
    other.

    For every scheme: equal states give the Euler flux, at rest and at Mach
    numbers 0.5 and 2 in directions oblique to the face; a gas at rest, and
    a contact at rest between two densities at one pressure, carry no mass
    and no energy and the pressure on the momentum; two sides supersonic in
    the same direction carry the Euler flux of the upwind side; a no-slip
    wall, the neighbour the mirror image of the owner, carries the pressure
    alone, and a wall with the flow into it carries no mass.

    For AUSM and AUSM+, two subsonic faces in closed form: the wall with the
    flow into it, whose momentum flux is \f$ 2 P^+(M) p \mathbf{n} \f$, and
    an owner at Mach number 0.5 against a neighbour at rest with the same
    speed of sound, whose interface Mach number is
    \f$ m = M^+(1/2) + M^-(0) \f$.

    For Roe: a shear discontinuity, equal density, pressure and normal
    velocity and different tangential velocities, carries the flux of the
    shear waves of the scheme in closed form, which is the upwind flux; on
    a transonic rarefaction of each acoustic wave, with the Roe speed
    between the two side speeds, and on the initial states of test 1 of
    Toro (2009), with the Roe speed of the wave u - a outside them, the flux
    is that of the upwind form of the scheme,
    \f$ \mathbf{F}_L + \sum_k \lambda_k^- \alpha_k \mathbf{K}_k \f$,
    computed here with the Harten-Hyman fix where it applies.

    The total enthalpy carries the reference of the enthalpy of the
    thermophysical model, -Cp Tstd, as in the solver.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "rhoThermo.H"
#include "zeroGradientFvPatchFields.H"
#include "AUSMFlux.H"
#include "AUSMPlusFlux.H"
#include "RoeFlux.H"
#include "HLLCFlux.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Primitive state of one side of the face
struct gasState
{
    scalar rho;
    vector U;
    scalar p;
};


//- Fluxes of mass, momentum and energy through the face
struct faceFlux
{
    scalar mass;
    vector momentum;
    scalar energy;
};


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    autoPtr<rhoThermo> thermoPtr(rhoThermo::New(mesh));
    rhoThermo& thermo = thermoPtr();

    const scalar gamma = thermo.gamma()()[0];

    // Reference of the enthalpy of the thermophysical model, hConst with
    // Tref = Tstd
    const scalar Href =
        -thermo.Cp()()[0]*Foam::constant::standard::Tstd.value();

    Info<< "gamma = " << gamma << nl
        << "Href = " << Href << nl << endl;

    // The internal face, its owner and neighbour
    const label facei = 0;
    const label own = mesh.owner()[facei];
    const label nei = mesh.neighbour()[facei];
    const vector n = mesh.Sf()[facei]/mesh.magSf()[facei];
    const scalar S = mesh.magSf()[facei];

    Info<< "Face normal = " << n << nl << endl;

    const wordList zeroGradientTypes
    (
        mesh.boundaryMesh().size(),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField rho
    (
        IOobject("rho", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity, 1),
        zeroGradientTypes
    );

    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh),
        mesh,
        dimensionedVector(dimVelocity, Zero),
        zeroGradientTypes
    );

    volScalarField H
    (
        IOobject("H", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(sqr(dimVelocity), 0),
        zeroGradientTypes
    );

    volScalarField& p = thermo.p();

    volScalarField a
    (
        IOobject("speedOfSound", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimVelocity, 1),
        zeroGradientTypes
    );

    surfaceScalarField massFlux
    (
        IOobject("massFlux", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity*dimVelocity*dimArea, 0)
    );
    massFlux.setOriented(true);

    surfaceVectorField momentumFlux
    (
        IOobject("momentumFlux", runTime.timeName(), mesh),
        mesh,
        dimensionedVector(dimPressure*dimArea, Zero)
    );
    momentumFlux.setOriented(true);

    surfaceScalarField energyFlux
    (
        IOobject("energyFlux", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity*pow3(dimVelocity)*dimArea, 0)
    );
    energyFlux.setOriented(true);

    // Speed of sound and total enthalpy of a state
    auto soundSpeed = [&](const gasState& s)
    {
        return Foam::sqrt(gamma*s.p/s.rho);
    };

    auto totalEnthalpy = [&](const gasState& s)
    {
        return gamma/(gamma - 1.0)*s.p/s.rho + 0.5*magSqr(s.U) + Href;
    };

    // Euler flux of a state through the face
    auto eulerFlux = [&](const gasState& s)
    {
        const scalar Un = s.U & n;

        return faceFlux
        {
            s.rho*Un*S,
            (s.rho*Un*s.U + s.p*n)*S,
            s.rho*Un*totalEnthalpy(s)*S
        };
    };

    // Flux of a scheme on the face between the two states
    auto evaluate =
        [&](fluxFunction& scheme, const gasState& L, const gasState& R)
    {
        rho[own] = L.rho;
        U[own] = L.U;
        p[own] = L.p;
        rho[nei] = R.rho;
        U[nei] = R.U;
        p[nei] = R.p;

        forAll(rho, celli)
        {
            const gasState s{rho[celli], U[celli], p[celli]};
            a[celli] = soundSpeed(s);
            H[celli] = totalEnthalpy(s);
        }

        rho.correctBoundaryConditions();
        U.correctBoundaryConditions();
        p.correctBoundaryConditions();
        a.correctBoundaryConditions();
        H.correctBoundaryConditions();

        scheme.updateFluxes
        (
            massFlux, momentumFlux, energyFlux, rho, U, H, p, a
        );

        return faceFlux
        {
            massFlux[facei],
            momentumFlux[facei],
            energyFlux[facei]
        };
    };

    label nTested = 0;
    label nFailed = 0;

    // Relative tolerance, on the scales of the fluxes of the two states
    const scalar tolerance = 1e-12;

    auto check =
        [&]
        (
            const word& scheme,
            const word& what,
            const faceFlux& F,
            const faceFlux& expected,
            const gasState& L,
            const gasState& R
        )
    {
        scalar rhoScale = 0;
        scalar pScale = 0;
        scalar EScale = 0;

        for (const gasState& s : {L, R})
        {
            const scalar c = soundSpeed(s) + mag(s.U);
            rhoScale = max(rhoScale, s.rho*c*S);
            pScale = max(pScale, (s.rho*sqr(c) + s.p)*S);
            EScale = max(EScale, s.rho*c*mag(totalEnthalpy(s))*S);
        }

        const scalar errMass = mag(F.mass - expected.mass)/rhoScale;
        const scalar errMomentum =
            mag(F.momentum - expected.momentum)/pScale;
        const scalar errEnergy = mag(F.energy - expected.energy)/EScale;

        const List<Tuple2<word, scalar>> errors
        ({
            {"mass", errMass},
            {"momentum", errMomentum},
            {"energy", errEnergy}
        });

        for (const auto& e : errors)
        {
            nTested++;

            const bool passed = e.second() < tolerance;

            if (!passed)
            {
                nFailed++;
            }

            Info<< "    " << scheme << ", " << what << ", " << e.first()
                << ": relative error = " << e.second()
                << (passed ? "" : "  FAILED") << endl;
        }
    };

    // Mass flux alone, on the scale rho (a + |U|) S
    auto checkMass =
        [&]
        (
            const word& scheme,
            const word& what,
            const faceFlux& F,
            const scalar expected,
            const gasState& L
        )
    {
        nTested++;

        const scalar err =
            mag(F.mass - expected)/(L.rho*(soundSpeed(L) + mag(L.U))*S);

        const bool passed = err < tolerance;

        if (!passed)
        {
            nFailed++;
        }

        Info<< "    " << scheme << ", " << what
            << ": relative error of the mass flux = " << err
            << (passed ? "" : "  FAILED") << endl;
    };

    // A condition on the states of a check
    auto checkCondition =
        [&](const word& scheme, const word& what, const bool condition)
    {
        nTested++;

        if (!condition)
        {
            nFailed++;
        }

        Info<< "    " << scheme << ", " << what << ": "
            << (condition ? "true" : "false  FAILED") << endl;
    };

    // Roe flux in the upwind form F_L + sum_k lambda_k^- alpha_k K_k, Toro
    // (2009), Section 11.2. On an acoustic wave with lambda_L < 0 < lambda_R
    // between the side state and the intermediate state, the wave is a
    // transonic rarefaction (nTransonic); where in addition the Roe speed
    // lies between lambda_L and lambda_R the Harten-Hyman fix replaces
    // lambda^- by lambda_L (lambda_R - lambda)/(lambda_R - lambda_L) on
    // u - a and by lambda - lambda_R (lambda - lambda_L)/(lambda_R - lambda_L)
    // on u + a (nFixed). The intermediate states carry the reference of the
    // enthalpy in their energy, rho E = p/(gamma - 1) + rho |u|^2/2 + rho Href
    auto roeUpwind =
        [&]
        (
            const gasState& L,
            const gasState& R,
            label& nTransonic,
            label& nFixed
        )
    {
        const scalar sL = Foam::sqrt(L.rho);
        const scalar sR = Foam::sqrt(R.rho);

        const scalar rhoT = sL*sR;
        const vector UT((sL*L.U + sR*R.U)/(sL + sR));
        const scalar HT =
            (sL*totalEnthalpy(L) + sR*totalEnthalpy(R))/(sL + sR);
        const scalar aT =
            Foam::sqrt((gamma - 1.0)*(HT - Href - 0.5*magSqr(UT)));
        const scalar unT = UT & n;

        const vector dU(R.U - L.U);
        const scalar dUn = dU & n;
        const vector dUt(dU - dUn*n);
        const scalar dp = R.p - L.p;

        const scalar alpha1 = (dp - rhoT*aT*dUn)/(2.0*sqr(aT));
        const scalar alpha2 = (R.rho - L.rho) - dp/sqr(aT);
        const scalar alpha5 = (dp + rhoT*aT*dUn)/(2.0*sqr(aT));

        const vector K1U(UT - aT*n);
        const scalar K1E = HT - unT*aT;
        const vector K5U(UT + aT*n);
        const scalar K5E = HT + unT*aT;

        const scalar lambda1 = unT - aT;
        const scalar lambda5 = unT + aT;

        scalar lambda1Minus = min(lambda1, scalar(0));
        const scalar lambda2Minus = min(unT, scalar(0));
        scalar lambda5Minus = min(lambda5, scalar(0));

        // Pressure and wave speed of a conservative state
        auto pressure = [&](const scalar r, const vector& m, const scalar E)
        {
            return (gamma - 1.0)*(E - r*Href - 0.5*magSqr(m)/r);
        };

        // Wave u - a, between the owner and U_L + alpha1 K1
        {
            const scalar r = L.rho + alpha1;
            const vector m(L.rho*L.U + alpha1*K1U);
            const scalar E = L.rho*totalEnthalpy(L) - L.p + alpha1*K1E;
            const scalar pr = pressure(r, m, E);

            if (r > 0 && pr > 0)
            {
                const scalar lL = (L.U & n) - soundSpeed(L);
                const scalar lR = (m & n)/r - Foam::sqrt(gamma*pr/r);

                if (lL < 0 && lR > 0)
                {
                    nTransonic++;

                    if (lL < lambda1 && lambda1 < lR)
                    {
                        nFixed++;
                        lambda1Minus = lL*(lR - lambda1)/(lR - lL);
                    }
                }
            }
        }

        // Wave u + a, between U_R - alpha5 K5 and the neighbour
        {
            const scalar r = R.rho - alpha5;
            const vector m(R.rho*R.U - alpha5*K5U);
            const scalar E = R.rho*totalEnthalpy(R) - R.p - alpha5*K5E;
            const scalar pr = pressure(r, m, E);

            if (r > 0 && pr > 0)
            {
                const scalar lL = (m & n)/r + Foam::sqrt(gamma*pr/r);
                const scalar lR = (R.U & n) + soundSpeed(R);

                if (lL < 0 && lR > 0)
                {
                    nTransonic++;

                    if (lL < lambda5 && lambda5 < lR)
                    {
                        nFixed++;
                        lambda5Minus = lambda5 - lR*(lambda5 - lL)/(lR - lL);
                    }
                }
            }
        }

        const faceFlux FL = eulerFlux(L);

        return faceFlux
        {
            FL.mass
          + (lambda1Minus*alpha1 + lambda2Minus*alpha2 + lambda5Minus*alpha5)
           *S,
            FL.momentum
          + (
                lambda1Minus*alpha1*K1U
              + lambda2Minus*(alpha2*UT + rhoT*dUt)
              + lambda5Minus*alpha5*K5U
            )*S,
            FL.energy
          + (
                lambda1Minus*alpha1*K1E
              + lambda2Minus
               *(
                    alpha2*(HT - sqr(aT)/(gamma - 1.0))
                  + rhoT*(UT & dUt)
                )
              + lambda5Minus*alpha5*K5E
            )*S
        };
    };

    // Directions oblique to the face, and two tangential to it
    const vector d1(vector(0.3, -0.8, 0.52)/mag(vector(0.3, -0.8, 0.52)));
    const vector d2(vector(-0.6, 0.2, 0.77)/mag(vector(-0.6, 0.2, 0.77)));

    vector t1(vector(0, 0, 1) - (vector(0, 0, 1) & n)*n);
    t1 /= mag(t1);
    const vector t2(n ^ t1);

    PtrList<fluxFunction> schemes(4);
    schemes.set(0, new fluxFunctions::AUSM(mesh));
    schemes.set(1, new fluxFunctions::AUSMPlus(mesh));
    schemes.set(2, new fluxFunctions::Roe(mesh));
    schemes.set(3, new fluxFunctions::HLLC(mesh));

    const wordList schemeNames({"AUSM", "AUSMPlus", "Roe", "HLLC"});

    const scalar rho0 = 1.0;
    const scalar p0 = 1.0/1.4;
    const scalar a0 = Foam::sqrt(gamma*p0/rho0);

    forAll(schemes, schemei)
    {
        fluxFunction& scheme = schemes[schemei];
        const word& name = schemeNames[schemei];

        Info<< name << endl;

        // Equal states: the Euler flux
        {
            const gasState rest{rho0, Zero, p0};

            check
            (
                name, "equal states at rest",
                evaluate(scheme, rest, rest), eulerFlux(rest), rest, rest
            );

            const gasState slowM{1.3, 0.5*Foam::sqrt(gamma*0.9/1.3)*d1, 0.9};

            check
            (
                name, "equal states at M = 0.5",
                evaluate(scheme, slowM, slowM), eulerFlux(slowM),
                slowM, slowM
            );

            const gasState fast{0.7, 2.0*Foam::sqrt(gamma*0.6/0.7)*d2, 0.6};

            check
            (
                name, "equal states at M = 2",
                evaluate(scheme, fast, fast), eulerFlux(fast), fast, fast
            );
        }

        // Contact at rest: no mass, no energy, the pressure on the momentum
        {
            const gasState L{1.0, Zero, p0};
            const gasState R{0.25, Zero, p0};

            const faceFlux expected{0, p0*n*S, 0};

            check
            (
                name, "contact at rest",
                evaluate(scheme, L, R), expected, L, R
            );
        }

        // Supersonic faces: the Euler flux of the upwind side
        {
            const scalar aL = Foam::sqrt(gamma*1.0/1.0);
            const scalar aR = Foam::sqrt(gamma*0.4/0.5);

            const gasState L{1.0, 2.0*aL*n + 0.3*aL*t1, 1.0};
            const gasState R{0.5, 2.5*aR*n - 0.4*aR*t2, 0.4};

            check
            (
                name, "supersonic along n",
                evaluate(scheme, L, R), eulerFlux(L), L, R
            );

            const gasState Lm{0.5, -2.5*aR*n + 0.2*aR*t2, 0.4};
            const gasState Rm{1.0, -2.0*aL*n - 0.5*aL*t1, 1.0};

            check
            (
                name, "supersonic against n",
                evaluate(scheme, Lm, Rm), eulerFlux(Rm), Lm, Rm
            );
        }

        // Reflective walls: the neighbour is the mirror image of the owner
        {
            const gasState L{1.2, 0.7*a0*t1, 0.8};
            const gasState R{1.2, -0.7*a0*t1, 0.8};

            const faceFlux expected{0, L.p*n*S, 0};

            check
            (
                name, "no-slip wall, u.n = 0",
                evaluate(scheme, L, R), expected, L, R
            );

            const gasState Li{1.2, 0.4*a0*n + 0.3*a0*t2, 0.8};
            const gasState Ri{1.2, -0.4*a0*n + 0.3*a0*t2, 0.8};

            checkMass
            (
                name, "wall, flow into it",
                evaluate(scheme, Li, Ri), 0, Li
            );
        }

        // AUSM and AUSM+: subsonic faces in closed form, on the split Mach
        // numbers and pressures of Liou and Steffen (1993) and Liou (1996),
        // with alpha = 3/16 and beta = 1/8 for AUSM+ and zero for AUSM
        if (name == "AUSM" || name == "AUSMPlus")
        {
            const scalar alphaP = (name == "AUSMPlus" ? 3.0/16.0 : 0);
            const scalar betaP = (name == "AUSMPlus" ? 1.0/8.0 : 0);

            auto MPlus = [&](const scalar M)
            {
                return 0.25*sqr(M + 1.0) + betaP*sqr(sqr(M) - 1.0);
            };

            auto MMinus = [&](const scalar M)
            {
                return -0.25*sqr(M - 1.0) - betaP*sqr(sqr(M) - 1.0);
            };

            auto PPlus = [&](const scalar M)
            {
                return
                    0.25*sqr(M + 1.0)*(2.0 - M)
                  + alphaP*M*sqr(sqr(M) - 1.0);
            };

            auto PMinus = [&](const scalar M)
            {
                return
                    0.25*sqr(M - 1.0)*(2.0 + M)
                  - alphaP*M*sqr(sqr(M) - 1.0);
            };

            // Wall, flow into it: m = 0 and p_1/2 = 2 P+(M) p, with
            // P-(-M) = P+(M)
            {
                const gasState L{1.2, 0.4*a0*n + 0.3*a0*t2, 0.8};
                const gasState R{1.2, -0.4*a0*n + 0.3*a0*t2, 0.8};

                const scalar M = 0.4*a0/soundSpeed(L);

                const faceFlux expected{0, 2.0*PPlus(M)*L.p*n*S, 0};

                check
                (
                    name, "wall, flow into it, closed form",
                    evaluate(scheme, L, R), expected, L, R
                );
            }

            // Owner at M = 0.5 against a neighbour at rest with the same
            // speed of sound: m = M+(1/2) + M-(0) > 0 carries the owner
            // state, and p_1/2 = P+(1/2) p_L + P-(0) p_R
            {
                const scalar aL = Foam::sqrt(gamma);
                const gasState L{1.0, 0.5*aL*n + 0.3*aL*t1, 1.0};
                const gasState R{0.5, Zero, 0.5};

                const scalar m = MPlus(0.5) + MMinus(0);
                const scalar p12 = PPlus(0.5)*L.p + PMinus(0)*R.p;
                const scalar massL = m*aL*L.rho;

                const faceFlux expected
                {
                    massL*S,
                    (massL*L.U + p12*n)*S,
                    massL*totalEnthalpy(L)*S
                };

                check
                (
                    name, "moving owner, neighbour at rest",
                    evaluate(scheme, L, R), expected, L, R
                );
            }
        }

        // Roe: the shear waves. Equal density, pressure and normal velocity:
        // only the shear waves have strength, rho Delta u_t, and
        //     F = F(mean) - |u_n|/2 rho (0, Delta u, Ubar . Delta u),
        // the upwind flux
        if (name == "Roe")
        {
            for (const scalar sign : {1.0, -1.0})
            {
                const scalar Un = sign*0.3*a0;
                const gasState L{1.1, Un*n + 0.8*a0*t1 - 0.2*a0*t2, 0.75};
                const gasState R{1.1, Un*n - 0.5*a0*t1 + 0.6*a0*t2, 0.75};

                const vector Ubar(0.5*(L.U + R.U));
                const vector deltaU(R.U - L.U);
                const scalar Hbar =
                    0.5*(totalEnthalpy(L) + totalEnthalpy(R));

                const faceFlux expected
                {
                    L.rho*Un*S,
                    (
                        L.rho*Un*Ubar + L.p*n
                      - 0.5*mag(Un)*L.rho*deltaU
                    )*S,
                    (
                        L.rho*Un*Hbar
                      - 0.5*mag(Un)*L.rho*(Ubar & deltaU)
                    )*S
                };

                const faceFlux F = evaluate(scheme, L, R);

                check
                (
                    name,
                    sign > 0
                  ? word("shear, u.n > 0") : word("shear, u.n < 0"),
                    F, expected, L, R
                );

                check
                (
                    name,
                    sign > 0
                  ? word("shear, u.n > 0, upwind")
                  : word("shear, u.n < 0, upwind"),
                    F, eulerFlux(sign > 0 ? L : R), L, R
                );
            }

            // Transonic rarefactions of u - a and, mirrored, of u + a, with
            // the Roe speed between the two side speeds: the fixed flux
            {
                const gasState L{1.0, 0.9*n + 0.2*t1, 1.0};
                const gasState R{0.5, 1.3*n + 0.2*t1, 0.4};

                label nTransonic = 0;
                label nFixed = 0;
                const faceFlux expected = roeUpwind(L, R, nTransonic, nFixed);

                checkCondition
                (
                    name, "rarefaction u - a, fix applies", nFixed == 1
                );

                check
                (
                    name, "rarefaction u - a, fixed flux",
                    evaluate(scheme, L, R), expected, L, R
                );

                const gasState Lm{0.5, -1.3*n + 0.2*t1, 0.4};
                const gasState Rm{1.0, -0.9*n + 0.2*t1, 1.0};

                nTransonic = 0;
                nFixed = 0;
                const faceFlux expectedm =
                    roeUpwind(Lm, Rm, nTransonic, nFixed);

                checkCondition
                (
                    name, "rarefaction u + a, fix applies", nFixed == 1
                );

                check
                (
                    name, "rarefaction u + a, fixed flux",
                    evaluate(scheme, Lm, Rm), expectedm, Lm, Rm
                );
            }

            // Initial states of test 1 of Toro (2009), and mirrored: a
            // transonic rarefaction with the Roe speed below lambda_L of u - a
            // (above lambda_R of u + a), where the flux is plain Roe
            {
                const gasState L{1.0, 0.75*n, 1.0};
                const gasState R{0.125, Zero, 0.1};

                label nTransonic = 0;
                label nFixed = 0;
                const faceFlux expected = roeUpwind(L, R, nTransonic, nFixed);

                checkCondition
                (
                    name, "Toro test 1, transonic, fix not applied",
                    nTransonic == 1 && nFixed == 0
                );

                check
                (
                    name, "Toro test 1, plain flux",
                    evaluate(scheme, L, R), expected, L, R
                );

                const gasState Lm{0.125, Zero, 0.1};
                const gasState Rm{1.0, -0.75*n, 1.0};

                nTransonic = 0;
                nFixed = 0;
                const faceFlux expectedm =
                    roeUpwind(Lm, Rm, nTransonic, nFixed);

                checkCondition
                (
                    name, "Toro test 1 mirrored, transonic, fix not applied",
                    nTransonic == 1 && nFixed == 0
                );

                check
                (
                    name, "Toro test 1 mirrored, plain flux",
                    evaluate(scheme, Lm, Rm), expectedm, Lm, Rm
                );
            }
        }

        Info<< endl;
    }

    if (nFailed)
    {
        Info<< nFailed << " of " << nTested << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nTested << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
