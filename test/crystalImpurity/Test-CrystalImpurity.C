/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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
    Test-CrystalImpurity

Description
    Checks the laws of incorporation of impurities in crystals and the
    population balance of crystals that carry them, crystalImpurity.

    1. The growth factor and the deposit ratio of every law against its
       formula, in the four cells of the case, whose concentrations,
       temperatures and supersaturations differ.

    2. Crystals that grow, form and dissolve in a solution of impurities. The
       first impurity is distributed between the crystals and the solution by
       the law of Burton, Prim and Slichter, whose coefficient depends on the
       growth rate, and slows growth down as in the model of Kubota and
       Mullin; the second follows the model of competitive adsorption, and
       the crystals have none of it at the start. The rate of growth does not
       depend on the size.

       In the case conditionalMeans, with the mean ratio of two impurities at
       every size, the moments \f$m_{p,j} = \langle L^p r_j \rangle\f$ of
       orders 3 to 5, those of the length and the concentrations obey the
       closed set

       \f[
           \frac{d m_{p,j}}{d t} = (p - 3) G m_{p - 1,j}
             + 3 G r_{d,j} m_{p - 1} + J r_{0,j} L_0^p,
       \f]

       which the test integrates with a classical fourth-order Runge-Kutta
       scheme on short steps. In the cell that dissolves the ratios do not
       change.

       In the case conditional, with the distribution of the ratio of one
       impurity and no nucleation, the crystals are of three sizes, and those
       of each size of two ratios that differ by a factor of three. The test
       integrates the length and the ratio of these six classes of crystals,
       and every moment of the set has to be theirs. The case conditionalTwo
       has a second impurity, of another ratio in every class.

       In the case conditionalNucleation the crystals form as well, a class of
       them in every step of the integration of the test. The moments of the
       length and the mass of the impurity have to be those of the classes;
       the other moments of the ratio depend on the closure of the quadrature
       of four sizes, and have to be within 10% of them.

       The mass of the solute and that of every impurity, in the solution and
       in the crystals, have to stay the same. Every other step is solved
       twice, as by a solver with outer iterations, and has to give the same
       result.

    3. In the case aggregatingCase the solution is saturated, and the same
       crystals aggregate and break into halves at constant rates. The change
       of every moment over a first, short step has to be that of the pairs
       and the fragments of the six classes, to the first order in the step.
       Over the long steps that follow, the number of crystals and the moment
       of order six of the length obey equations of their own, and the mass of
       the crystals and of the impurity do not change.

       In the case efficiencyCase the solution grows the crystals, and they
       aggregate with the efficiency of Hounslow, which depends on the rate
       of growth: that of crystals the impurity slows down, by a quarter to
       all of it.

    4. In the case flowCase the solution goes round four cells. At saturation
       the moments have to follow the first-order upwind transport, exact for
       every moment of the set, into a cell that has no crystals and, by
       round-off, a concentration of the impurity below zero. The crystals
       then grow, and the solute and the impurities of the domain have to
       stay the same.

    Run from the directory of the case.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "populationBalanceModel.H"
#include "impurityIncorporationModel.H"
#include "physicoChemicalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Report a check and return the number of failures, zero or one
label check
(
    const string& name,
    const scalar value,
    const scalar expected,
    const scalar scale,
    const scalar tolerance
)
{
    const scalar error = mag(value - expected)/scale;
    const bool failed = !(error <= tolerance);

    Info<< (failed ? "    FAILED: " : "    passed: ") << name.c_str()
        << ": " << value << ", expected " << expected
        << ", relative error " << error << endl;

    return failed;
}


//- A dictionary from a string
dictionary dictOf(const string& entries)
{
    return dictionary(IStringStream(entries)());
}


//- Relative supersaturation on the mass of solvent, for the density of the
//  solution of the cases
scalar supersaturation(const scalar C, const scalar Csat)
{
    const scalar rho = 1080;

    return (C/(rho - C))/(Csat/(rho - Csat)) - 1;
}


//- Concentration at saturation of potassium sulfate, for the density of the
//  solution of the cases
scalar saturation(const scalar T)
{
    const scalar w =
        1e-3*(-688.302247 + 3.59000071*T - 0.00294146913*sqr(T));

    return 1080*w/(1 + w);
}


//- Concentrations, temperature and supersaturation of a cell
struct cellState
{
    scalar C;
    scalar Ci;
    scalar T;
    scalar sigma;
};


//- Growth factor of Kubota and Mullin
scalar KubotaMullin(const cellState& s, const scalar K, const scalar beta)
{
    const scalar theta = K*s.Ci/(1 + K*s.Ci);

    return s.sigma > 0 ? max(1 - beta*theta/(s.T*s.sigma), scalar(0)) : 0;
}


//- Partition coefficient of Burton, Prim and Slichter
scalar BPS(const scalar keq, const scalar G, const scalar delta, const scalar D)
{
    return keq/(keq + (1 - keq)*Foam::exp(-G*delta/D));
}


//- Check 1: the laws against their formulas. Returns the number of failures.
label checkLaws
(
    const fvMesh& mesh,
    const populationBalanceSubModels::soluteExchange& solute,
    const volScalarField& Ci
)
{
    Info<< nl << "Check 1: laws of incorporation" << endl;

    label nFailed = 0;

    const string adsorption("eta 2e-4; rhoi 1200;");
    const scalar full =
        2e-4*1200*constant::mathematical::pi
       /(3*solute.rhoCrystal()*solute.shapeFactor());

    const scalar Rgas = constant::physicoChemical::R.value();
    const scalar G = 3e-8;

    forAll(Ci, celli)
    {
        const cellState s
        {
            solute.C()[celli],
            Ci[celli],
            solute.T()[celli],
            solute.sigma()[celli]
        };

        const scalar theta = 80*s.Ci/(1 + 80*s.Ci);
        const scalar ratio = s.Ci/s.C;
        const scalar effect =
            s.sigma > 0 ? 4.6*theta/(s.T*s.sigma) : GREAT;

        // Kubota and Mullin with a constant that depends on the temperature
        const scalar KT = 80*Foam::exp(2e3/(Rgas*s.T));
        const scalar thetaT = KT*s.Ci/(1 + KT*s.Ci);
        const scalar effectT =
            s.sigma > 0 ? 4.6*thetaT/(s.T*s.sigma) : GREAT;

        // Competitive adsorption, and adsorption on the mole fraction
        const scalar thetaC = 2*s.Ci/(1 + 2*s.Ci + 0.01*s.C);
        const scalar X =
            s.Ci/0.02698
           /(s.Ci/0.02698 + s.C/0.1361 + 1000/0.018015);
        const scalar KX = Foam::exp(3e4/(Rgas*s.T))*X;

        // Miura
        const scalar S = 1 + s.sigma;
        const scalar l = 1/Foam::log(max(S, scalar(1) + 1e-12));
        const scalar tH = Foam::tanh(l);
        const scalar tI = Foam::tanh(l/0.8);
        const scalar KM =
            S > 1 + 1e-9
          ? 0.8*0.5*S
           /(
                0.8*0.5/0.1
              + tH/tI*(1 + 1.2*tI/1.5)/(1 + tH/2.0)*(S - 1)
            )
          : 0.1;

        // Maeda, Majumder and Borsos
        const auto km = [](const scalar g)
        {
            return g/(1 - Foam::exp(-g/1e-5));
        };
        const scalar Kd =
            1 - 0.95*Foam::sqrt(1e-9*km(G)/(G*km(1e-9)));
        const scalar chi =
            Kd*s.Ci/0.02698/(s.Ci/0.02698 + s.C/0.1361);

        const wordList names
        ({
            "KubotaMullin", "CabreraVermilyea",
            "Bliznakov", "Davey", "CAM", "BPS", "Schutt", "Quon",
            "Capellades", "Miura", "MaedaMajumderBorsos"
        });

        const List<string> entries
        ({
            adsorption + "K 80; beta 4.6; deltaG 2e3;",
            adsorption + "K 80; beta 4.6;",
            adsorption + "K 80; limitingGrowthRatio 0.2;",
            adsorption
              + "deltaG -3e4; Mi 0.02698; Mh 0.1361; Msolvent 0.018015;"
                "rhoSolvent 1000;",
            adsorption + "Ki 2; Ks 0.01;",
            "keq 0.05; deltaB 1e-5; D 1e-9;"
            "inhibitionModel { impurityIncorporationModel KubotaMullin;"
            "K 80; beta 4.6; }",
            "xHsat 0.03; xIsat 0.01; deltaH 1.2e4; deltaB 1e-5; D 1e-9;",
            "a 2; b 0.05;",
            "a 2.633e7; b -0.133;",
            "kappa1 0.8; kappa2 1.2; kappa3 0.5; Ke 0.1; betaH 2; betaI 1.5;"
            "lambda0 1;",
            "Ke 0.05; Gmin 1e-9; km0 1e-5; Mi 0.02698; Mh 0.1361;"
            "inclusion { epsOcc 1e-3; }"
        });

        const scalarList factors
        ({
            max(1 - effectT, scalar(0)),
            Foam::sqrt(max(1 - 2*effect, scalar(0))),
            1 - 0.8*theta,
            1/(1 + KX),
            1 - thetaC,
            max(1 - effect, scalar(0)),
            1, 1, 1, 1, 1
        });

        const scalarList deposits
        ({
            full*thetaT,
            full*theta,
            full*theta,
            full*KX/(1 + KX),
            full*thetaC,
            BPS(0.05, G, 1e-5, 1e-9)*ratio,
            BPS(3*Foam::exp(-1.2e4/(Rgas*s.T)), G, 1e-5, 1e-9)*ratio,
            (2*s.Ci/(s.Ci + s.C) + 0.05)*ratio,
            (2.633e7*G - 0.133)*ratio,
            KM*ratio,
            chi/(1 - chi)*0.02698/0.1361 + 1e-3*s.Ci/solute.rhoCrystal()
        });

        forAll(names, lawi)
        {
            const dictionary dict
            (
                dictOf
                (
                    "impurityIncorporationModel " + names[lawi] + ";"
                  + entries[lawi]
                )
            );

            autoPtr<populationBalanceSubModels::impurityIncorporationModel> law
            (
                populationBalanceSubModels::impurityIncorporationModel::New
                (
                    dict,
                    mesh,
                    solute,
                    Ci
                )
            );

            nFailed += check
            (
                names[lawi] + ", growth factor in cell " + Foam::name(celli),
                law->growthFactor(celli),
                factors[lawi],
                1,
                1e-9
            );

            nFailed += check
            (
                names[lawi] + ", deposit ratio in cell " + Foam::name(celli),
                law->depositRatio(celli, G),
                deposits[lawi],
                max(mag(deposits[lawi]), scalar(1e-30)),
                1e-9
            );
        }
    }

    // A coefficient a correlation gives below zero
    const dictionary dict
    (
        dictOf("impurityIncorporationModel Capellades; a 2.633e7; b -0.133;")
    );

    nFailed += check
    (
        "Capellades, deposit ratio at a low growth rate",
        populationBalanceSubModels::impurityIncorporationModel::New
        (
            dict,
            mesh,
            solute,
            Ci
        )->depositRatio(0, 1e-9),
        0,
        1,
        0
    );

    return nFailed;
}


//- The laws and coefficients of the cases: the growth rate and the deposit
//  ratios in a solution
void kinetics
(
    const scalar C,
    const scalarList& Ci,
    const scalar T,
    const scalar Csat,
    const scalar crystalMass,
    const scalar beta,
    scalar& sigma,
    scalar& G,
    scalarList& deposit
)
{
    sigma = supersaturation(C, Csat);

    // Growth factors: Kubota and Mullin with the first impurity, competitive
    // adsorption with the second
    scalar factor = KubotaMullin(cellState{C, Ci[0], T, sigma}, 0.5, beta);
    scalar theta = 0;

    if (Ci.size() > 1)
    {
        theta = 0.5*Ci[1]/(1 + 0.5*Ci[1] + 0.01*C);
        factor = max(factor - theta, scalar(0));
    }

    G = sigma > 0 ? 4e-6*Foam::pow(sigma, 1.5)*factor : 6e-6*sigma;

    deposit.setSize(Ci.size());
    deposit[0] = BPS(0.05, G, 1e-5, 1e-10)*Ci[0]/C;

    if (Ci.size() > 1)
    {
        deposit[1] =
            2e-4*1200*constant::mathematical::pi/(3*crystalMass)*theta;
    }
}


//- Integrate y' = f(y) with the classical fourth-order Runge-Kutta scheme
template<class Rates>
void integrate
(
    const Rates& f,
    scalarField& y,
    const scalar time,
    const label nSteps
)
{
    const scalar h = time/nSteps;

    for (label stepi = 0; stepi < nSteps; stepi++)
    {
        const scalarField k1(f(y));
        const scalarField k2(f(scalarField(y + 0.5*h*k1)));
        const scalarField k3(f(scalarField(y + 0.5*h*k2)));
        const scalarField k4(f(scalarField(y + h*k3)));

        y += h/6*(k1 + 2*k2 + 2*k3 + k4);
    }
}


//- Classes of crystals, each of one length and one ratio of every impurity,
//  at the start those of the cases
struct crystals
{
    DynamicList<scalar> n;
    DynamicList<scalar> L;
    List<DynamicList<scalar>> r;

    crystals()
    :
        n(scalarList({1e9, 1e9, 1.5e9, 1.5e9, 0.5e9, 0.5e9})),
        L(scalarList({6e-5, 6e-5, 1e-4, 1e-4, 1.5e-4, 1.5e-4})),
        r(2)
    {
        r[0] = scalarList({1e-5, 3e-5, 1e-5, 3e-5, 1e-5, 3e-5});
        r[1] = scalarList({2e-6, 4e-6, 1e-6, 5e-6, 3e-6, 2e-6});
    }

    //- Moment of orders p in the length, k and l in the ratios
    scalar moment(const scalar p, const label k, const label l = 0) const
    {
        scalar m = 0;

        forAll(n, i)
        {
            m +=
                n[i]*Foam::pow(L[i], p)
               *Foam::pow(r[0][i], k)*Foam::pow(r[1][i], l);
        }

        return m;
    }

    //- Grow every class by dL, the layer having the ratios given, or
    //  dissolve it
    void grow(const scalar dL, const scalarList& deposit)
    {
        forAll(n, i)
        {
            const scalar L0 = L[i];
            L[i] += dL;

            if (dL > 0)
            {
                const scalar kept = pow3(L0/L[i]);

                forAll(deposit, j)
                {
                    r[j][i] = kept*r[j][i] + (1 - kept)*deposit[j];
                }
            }
        }
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    label nFailed = 0;

    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimVolume/dimTime, Zero)
    );

    IOdictionary populationBalanceProperties
    (
        IOobject
        (
            "populationBalanceProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const dictionary& coeffs =
        populationBalanceProperties.subDict("crystalImpurityCoeffs");

    const bool aggregating = coeffs.get<Switch>("aggregation");
    const bool colliding =
        aggregating
     && coeffs.subDict("aggregationKernel").get<word>("aggregationKernel")
     == "coalescence";
    const bool flowing = coeffs.getOrDefault<Switch>("flowing", false);

    // Constant of the inhibition by the first impurity
    const scalar beta =
        coeffs.subDict("impurities").begin()->dict()
       .subDict("inhibitionModel").get<scalar>("beta");

    const label nImpurities = coeffs.subDict("impurities").size();

    if (aggregating && nImpurities > 1)
    {
        FatalErrorInFunction
            << "The references with aggregation are those of one impurity."
            << exit(FatalError);
    }

    if (!aggregating && !flowing)
    {
        const populationBalanceSubModels::soluteExchange solute
        (
            coeffs.subDict("soluteExchange"),
            mesh
        );

        const volScalarField Ci
        (
            IOobject
            (
                "Ci1",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh
        );

        nFailed += checkLaws(mesh, solute, Ci);
    }

    Info<< nl << "Check " << (flowing ? 4 : aggregating ? 3 : 2)
        << ": crystals and impurities in four cells" << endl;

    autoPtr<populationBalanceModel> populationBalance
    (
        populationBalanceModel::New
        (
            "populationBalance",
            populationBalanceProperties,
            phi
        )
    );

    // The moments of the set, of order p in the length and k and l in the
    // ratios of the impurities
    DynamicList<FixedList<label, 3>> orders;
    UPtrList<const volScalarField> moments;

    for (label l = 0; l < (nImpurities > 1 ? 4 : 1); l++)
    {
        for (label k = 0; k < 4; k++)
        {
            for (label p = 0; p < 10; p++)
            {
                word name("moment." + Foam::name(p) + "_" + Foam::name(k));

                if (nImpurities > 1)
                {
                    name += "_" + Foam::name(l);
                }

                const volScalarField* momentPtr =
                    mesh.cfindObject<volScalarField>
                    (
                        name + ".populationBalance"
                    );

                if (momentPtr)
                {
                    orders.append(FixedList<label, 3>({p, k, l}));
                    moments.append(momentPtr);
                }
            }
        }
    }

    // The place of the moment of order p in the length and k in the ratio of
    // impurity j
    const auto position = [&](const label p, const label k, const label j)
    {
        return
            orders.find
            (
                FixedList<label, 3>({p, j == 0 ? k : 0, j == 1 ? k : 0})
            );
    };

    const auto nameOf = [&](const label mi)
    {
        return
            "moment (" + Foam::name(orders[mi][0]) + ","
          + Foam::name(orders[mi][1]) + "," + Foam::name(orders[mi][2]) + ")";
    };

    // Whether the set holds the means of the ratios alone
    const bool means = position(0, 1, 0) < 0;

    const bool nucleating = coeffs.get<Switch>("nucleation");

    const scalar crystalMass = 2662*0.6;

    const volScalarField& C = mesh.lookupObject<volScalarField>("C");
    const volScalarField& T = mesh.lookupObject<volScalarField>("T");
    const volScalarField& sigma = mesh.lookupObject<volScalarField>("sigma");

    UPtrList<const volScalarField> Ci(nImpurities);
    forAll(Ci, j)
    {
        Ci.set
        (
            j,
            mesh.cfindObject<volScalarField>("Ci" + Foam::name(j + 1))
        );
    }

    const label nCells = mesh.nCells();

    List<scalarField> start(nCells, scalarField(moments.size()));
    scalarList mass(nCells);
    List<scalarList> impurityMass(nCells, scalarList(nImpurities));
    scalarList Csat(nCells);

    forAll(start, celli)
    {
        forAll(moments, mi)
        {
            start[celli][mi] = moments[mi][celli];
        }

        mass[celli] =
            C[celli] + crystalMass*start[celli][position(3, 0, 0)];
        Csat[celli] = saturation(T[celli]);

        forAll(Ci, j)
        {
            impurityMass[celli][j] =
                Ci[j][celli] + crystalMass*start[celli][position(3, 1, j)];
        }
    }

    const scalar Ka = 1e-13;
    const scalar Kb = 2e-3;

    if (aggregating)
    {
        // The rates of the six classes of crystals, over a short step
        const crystals c;
        const scalar h = 1e-2;

        runTime.setDeltaT(h);
        runTime++;
        populationBalance->solve();

        forAll(start, celli)
        {
            scalar s = 0;
            scalar G = 0;
            scalarList deposit;

            kinetics
            (
                mass[celli] - crystalMass*c.moment(3, 0),
                scalarList
                (
                    1,
                    impurityMass[celli][0] - crystalMass*c.moment(3, 1)
                ),
                T[celli],
                Csat[celli],
                crystalMass,
                beta,
                s,
                G,
                deposit
            );

            if (mag(s) < 1e-12)
            {
                G = 0;
            }

            Info<< nl << "  Cell " << celli << ", growth rate " << G << endl;

            // Kernel of a pair: constant, or that of Hounslow in the shear
            // of the case
            const auto kernel = [&](const scalar L1, const scalar L2)
            {
                if (!colliding)
                {
                    return Ka;
                }

                if (G <= 0)
                {
                    return scalar(0);
                }

                const scalar rate = Foam::sqrt(0.03/1e-6);
                const scalar M = 1.35*G/(sqr(rate)*1e-3*L1*L2);

                return
                    0.01*0.1618*rate*pow3(L1 + L2)
                   *0.5
                   *(
                        1
                      + Foam::erf
                        (
                            Foam::log(M/1.66)
                           /(Foam::sqrt(2.0)*Foam::log(1.73))
                        )
                    );
            };

            forAll(moments, mi)
            {
                const label p = orders[mi][0];
                const label k = orders[mi][1];

                scalar rate = 0;

                if (!colliding)
                {
                    rate = Kb*(Foam::pow(2.0, 1 - p/3.0) - 1)*c.moment(p, k);
                }

                scalar scale = mag(rate);

                forAll(c.n, a)
                {
                    const scalar grown =
                        c.n[a]*G*Foam::pow(c.L[a], p - 1)
                       *(
                            p*Foam::pow(c.r[0][a], k)
                          + (
                                k > 0 && G > 0
                              ? 3*k*Foam::pow(c.r[0][a], k - 1)
                               *(deposit[0] - c.r[0][a])
                              : 0
                            )
                        );

                    rate += grown;
                    scale += mag(grown);

                    forAll(c.n, b)
                    {
                        const scalar va = pow3(c.L[a]);
                        const scalar vb = pow3(c.L[b]);
                        const scalar r =
                            (va*c.r[0][a] + vb*c.r[0][b])/(va + vb);

                        const scalar pairs =
                            0.5*kernel(c.L[a], c.L[b])*c.n[a]*c.n[b];
                        const scalar born =
                            Foam::pow(va + vb, p/3.0)*Foam::pow(r, k);

                        rate +=
                            pairs
                           *(
                                born
                              - Foam::pow(c.L[a], p)*Foam::pow(c.r[0][a], k)
                              - Foam::pow(c.L[b], p)*Foam::pow(c.r[0][b], k)
                            );

                        scale += pairs*born;
                    }
                }

                nFailed += check
                (
                    "rate of moment (" + Foam::name(p) + "," + Foam::name(k)
                  + ")",
                    (moments[mi][celli] - start[celli][mi])/h,
                    rate,
                    max(scale, 1e-7*c.moment(p, k)),
                    1e-3
                );
            }
        }

        forAll(start, celli)
        {
            forAll(moments, mi)
            {
                start[celli][mi] = moments[mi][celli];
            }
        }

        runTime.setDeltaT(60);
    }

    if (flowing)
    {
        // A step at rest: the cell without crystals, where the impurity is
        // below zero by round-off, stays as it is
        runTime++;
        populationBalance->solve();

        // The solution goes round the four cells, half a cell in a step
        const scalar Co = 0.5;
        const labelList ring({0, 1, 3, 2});
        const scalar V = mesh.V()[0];

        forAll(phi, facei)
        {
            const label from = ring.find(mesh.owner()[facei]);
            const label to = ring.find(mesh.neighbour()[facei]);

            phi[facei] =
                (to == (from + 1) % 4 ? 1 : -1)*Co*V
               /runTime.deltaTValue();
        }

        volScalarField& solute = mesh.lookupObjectRef<volScalarField>("C");

        const auto total = [&](const label j)
        {
            scalar sum = 0;

            forAll(solute, celli)
            {
                sum +=
                    j < 0
                  ? solute[celli]
                  + crystalMass*moments[position(3, 0, 0)][celli]
                  : Ci[j][celli]
                  + crystalMass*moments[position(3, 1, j)][celli];
            }

            return sum;
        };

        // At saturation nothing but the flow moves the crystals
        for (label stepi = 0; stepi < 4; stepi++)
        {
            const List<scalarField> before(start);

            forAll(ring, i)
            {
                start[ring[i]] =
                    (1 - Co)*before[ring[i]]
                  + Co*before[ring[(i + 3) % 4]];
            }

            runTime++;
            populationBalance->solve();
        }

        forAll(start, celli)
        {
            forAll(moments, mi)
            {
                nFailed += check
                (
                    nameOf(mi) + " in cell "
                  + Foam::name(celli),
                    moments[mi][celli],
                    start[celli][mi],
                    max
                    (
                        mag(start[celli][mi]),
                        1e-9*start[celli][position(orders[mi][0], 0, 0)]
                    ),
                    1e-9
                );
            }
        }

        // Then they grow, and what they take leaves the solution, whatever the
        // number of times a step is solved
        forAll(solute, celli)
        {
            solute[celli] *= 1.1;
        }

        const scalar soluteMass = total(-1);
        const scalar firstMass = total(0);
        const scalar secondMass = total(1);
        const scalar m30 = sum(moments[position(3, 0, 0)].primitiveField());

        for (label stepi = 0; stepi < 4; stepi++)
        {
            runTime++;
            populationBalance->solve();
            populationBalance->solve();
        }

        nFailed += check
        (
            "crystals that grew by more than 1%",
            min
            (
                sum(moments[position(3, 0, 0)].primitiveField())/m30,
                scalar(1.01)
            ),
            1.01,
            1,
            0
        );

        nFailed += check
        (
            "solute of the domain", total(-1), soluteMass, soluteMass, 1e-12
        );
        nFailed += check
        (
            "impurity 1 of the domain", total(0), firstMass, firstMass, 1e-12
        );
        nFailed += check
        (
            "impurity 2 of the domain", total(1), secondMass, secondMass, 1e-12
        );

        runTime.setEndTime(runTime.value());
    }

    const scalar startTime = runTime.value();

    while (!flowing && runTime.run())
    {
        runTime++;
        populationBalance->solve();

        // The outer iterations of a solver: the step is the same
        if (runTime.timeIndex() % 2)
        {
            populationBalance->solve();
        }
    }

    const scalar time = runTime.value() - startTime;

    for (label celli = 0; !flowing && celli < nCells; celli++)
    {
        Info<< nl << "  Cell " << celli << ", sigma " << sigma[celli] << endl;

        const scalarField& m0 = start[celli];

        // The state of the solution for the masses the crystals hold
        const auto solution = [&]
        (
            const scalar m3,
            const scalarList& m31,
            scalar& s,
            scalar& G,
            scalarList& deposit
        )
        {
            scalarList c(nImpurities);

            forAll(c, j)
            {
                c[j] = impurityMass[celli][j] - crystalMass*m31[j];
            }

            kinetics
            (
                mass[celli] - crystalMass*m3,
                c,
                T[celli],
                Csat[celli],
                crystalMass,
                beta,
                s,
                G,
                deposit
            );
        };

        scalarField expected(m0);

        if (colliding)
        {
            // Only the masses are known
            expected = -1;
        }
        else if (aggregating)
        {
            // The number of crystals, and the moment of order six
            const label zero = position(0, 0, 0);
            const label six = position(6, 0, 0);

            const scalar q = 0.5*Ka*m0[zero]/Kb;
            const scalar e = Foam::exp(Kb*time);
            const scalar limit = 2*Ka*sqr(m0[position(3, 0, 0)])/Kb;

            expected = -1;
            expected[zero] = m0[zero]*e/(1 + q*(e - 1));
            expected[six] =
                limit + (m0[six] - limit)*Foam::exp(-0.5*Kb*time);
            expected[position(3, 0, 0)] = m0[position(3, 0, 0)];
            expected[position(3, 1, 0)] = m0[position(3, 1, 0)];
        }
        else if (means)
        {
            const auto rates = [&](const scalarField& y)
            {
                scalar s = 0;
                scalar G = 0;
                scalarList deposit;
                scalarList m31(nImpurities);

                forAll(m31, j)
                {
                    m31[j] = y[position(3, 1, j)];
                }

                solution(y[position(3, 0, 0)], m31, s, G, deposit);

                const scalar J = s > 0 ? 1e9*sqr(s) : 0;
                const scalarList r0({1e-5, 0});

                scalarField f(y.size(), Zero);

                forAll(y, mi)
                {
                    const label p = orders[mi][0];
                    const label j = orders[mi][2];

                    if (orders[mi][1] + orders[mi][2] == 0)
                    {
                        f[mi] = J*Foam::pow(1e-6, p);

                        if (p > 0)
                        {
                            f[mi] += p*G*y[mi - 1];
                        }
                    }
                    else if (G > 0)
                    {
                        f[mi] =
                            3*G*deposit[j]*y[position(p - 1, 0, 0)]
                          + J*r0[j]*Foam::pow(1e-6, p);

                        if (p > 3)
                        {
                            f[mi] += (p - 3)*G*y[mi - 1];
                        }
                    }
                    else
                    {
                        // The ratios do not change
                        f[mi] =
                            p*G*y[position(p - 1, 0, 0)]
                           *m0[position(3, 1, j)]/m0[position(3, 0, 0)];
                    }
                }

                return f;
            };

            integrate(rates, expected, time, 10000);
        }
        else
        {
            // The classes of crystals, and one more of nuclei at every step,
            // with the midpoint rule
            crystals c;
            const label nSteps = nucleating ? 3000 : 60000;
            const scalar h = time/nSteps;

            const auto state = [&]
            (
                const crystals& x,
                scalar& s,
                scalar& G,
                scalarList& deposit
            )
            {
                scalarList m31(nImpurities);

                forAll(m31, j)
                {
                    m31[j] = x.moment(3, j == 0, j == 1);
                }

                solution(x.moment(3, 0), m31, s, G, deposit);
            };

            // The nuclei formed in the time dt, half of it ago
            const auto nucleate = [&]
            (
                crystals& x,
                const scalar s,
                const scalar G,
                const scalarList& deposit,
                const scalar dt
            )
            {
                if (nucleating && s > 0)
                {
                    const scalar L0 = 1e-6;
                    const scalar L = L0 + 0.5*G*dt;
                    const scalar kept = pow3(L0/L);

                    x.n.append(1e9*sqr(s)*dt);
                    x.L.append(L);
                    x.r[0].append(kept*1e-5 + (1 - kept)*deposit[0]);
                    x.r[1].append
                    (
                        nImpurities > 1 ? (1 - kept)*deposit[1] : scalar(0)
                    );
                }
            };

            scalar s = 0;
            scalar G = 0;
            scalarList deposit;

            for (label stepi = 0; stepi < nSteps; stepi++)
            {
                crystals middle(c);
                state(c, s, G, deposit);
                middle.grow(0.5*h*G, deposit);
                nucleate(middle, s, G, deposit, 0.5*h);

                state(middle, s, G, deposit);
                c.grow(h*G, deposit);
                nucleate(c, s, G, deposit, h);
            }

            forAll(expected, mi)
            {
                expected[mi] =
                    c.moment(orders[mi][0], orders[mi][1], orders[mi][2]);
            }
        }

        forAll(moments, mi)
        {
            if (expected[mi] < 0)
            {
                continue;
            }

            // With nuclei of every age, the moments of the ratios but their
            // masses depend on the closure of the quadrature
            const label powers = orders[mi][1] + orders[mi][2];
            const bool closed =
                means || !nucleating || powers == 0
             || (powers == 1 && orders[mi][0] == 3);

            nFailed += check
            (
                nameOf(mi),
                moments[mi][celli],
                expected[mi],
                max(expected[mi], VSMALL),
                closed ? 1e-6 : 0.1
            );
        }

        if (!aggregating)
        {
            const scalar sigma0 =
                supersaturation
                (
                    mass[celli] - crystalMass*m0[position(3, 0, 0)],
                    Csat[celli]
                );

            nFailed += check
            (
                "supersaturation of the sign it started with",
                min(sigma[celli]*sign(sigma0), scalar(0)),
                0,
                1,
                1e-9
            );
        }

        nFailed += check
        (
            "mass of the solute and the crystals",
            C[celli] + crystalMass*moments[position(3, 0, 0)][celli],
            mass[celli],
            mass[celli],
            1e-12
        );

        forAll(Ci, j)
        {
            nFailed += check
            (
                "mass of impurity " + Foam::name(j + 1),
                Ci[j][celli] + crystalMass*moments[position(3, 1, j)][celli],
                impurityMass[celli][j],
                impurityMass[celli][j],
                1e-12
            );
        }
    }

    if (nFailed)
    {
        FatalErrorInFunction
            << nFailed << " checks failed." << exit(FatalError);
    }

    Info<< nl << "All checks passed." << nl << nl << "End" << endl;

    return 0;
}


// ************************************************************************* //
