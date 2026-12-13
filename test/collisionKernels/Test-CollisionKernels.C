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
    Test-CollisionKernels

Description
    The zeroth-order sources of the Boltzmann and BGK collision kernels, on
    nodes set by the test in one cell:

    - Boltzmann: two nodes of one size, of relative velocity g along a
      diagonal and along x. The source of every moment of CHyQMOM in three
      dimensions is

      \f[
          C_l = \frac{6 g_0}{d} \sum_a \sum_b n_a n_b |g_{ab}|
              I_l(\omega, v_a, g_{ab}),
          \quad
          I_l = \frac{1}{\pi} \int_{\hat{g} \cdot k > 0} (\hat{g} \cdot k)
              \left[\psi_l(v - \omega (g \cdot k) k) - \psi_l(v)\right] dk
      \f]

      with the integral over the unit hemisphere evaluated by quadrature,
      exact for these polynomials. The coefficient of the moments
      (4 0 0), (0 4 0) and (0 0 4) has the term
      \f$(\omega^4/80) |g|^4\f$ (Marchisio and Fox, 2013, Table 6.3),
      which along a diagonal differs from \f$\sum_i g_i^4\f$.
    - BGK and esBGK without a size, implicit, with three and with two
      velocity components: a population of four nodes with an anisotropic
      covariance is relaxed over a step \f$\Delta t = r \tau\f$, r from
      0.1 to 1e6. The moments of order zero and one are not changed, to the
      last digit; every other moment is the mean
      \f$(m^\ast + r m_{eq})/(1 + r)\f$ of the transported one and of that
      of the Gaussian of the end of the step; a cell that holds less than
      minM0 is not relaxed. With BGK the granular
      temperature is conserved and the covariance returns to it,
      \f$\sigma = (\sigma^* + r \Theta I)/(1 + r)\f$. With esBGK, e = 0.8,
      the temperature decays to
      \f$\Theta^\ast/(1 + r (1 - a_1 - b_1))\f$ and
      the covariance is
      \f$(\sigma^* + r a_1 \Theta I)/(1 + r (1 - b_1))\f$, the implicit
      Euler step of the second moments, \f$\tau\f$ on the temperature
      before the step.
    - BGK, split: one population of a size, or the same population split
      evenly between two sizes of the same diameter, has the same sources.
    - BGK, rates: the rate of collision of size i with size j is
      \f$24 g_{ij} \alpha_j \chi^3 E_{ij}^{1/2}/(\sqrt{2 \pi} d_{ij})\f$,
      \f$\chi = d_{ij}/d_j\f$, \f$d_{ij} = (d_i + d_j)/2\f$,
      \f$E_{ij} = \Theta_i + \Theta_j + |U_i - U_j|^2/3\f$
      (Fox et al., 2024, Eqs. A.6-A.7), with \f$g_{ij}\f$ that of Santos
      et al. on the total volume fraction and the Sauter diameter; over
      \f$g_{ij}\f$ it does not depend on \f$\alpha_i\f$ and is linear in
      \f$\alpha_j\f$.
    - BGK, cold streams: two sizes of equal mass, each at one velocity,
      of relative velocity g. The second moment of the equilibrium of a
      pair about the velocity of the size is that of elastic hard spheres,
      \f$g g/4 + |g|^2 I/12\f$: the mean shift \f$-g/2\f$ and the isotropic
      covariance \f$|g|^2 I/12\f$, energy transverse to g included.
    - Boltzmann, the cell of the riser of diluteVdfTransportFoam: two
      sizes, each cold, at rest across the pipe and in relative motion
      along it. One explicit step of the source, of 1e-8 s and 1e-12 s,
      scatters energy into the two directions across the pipe alike, and
      sizeCHyQMOM returns it: \f$M_{0200} = M_{0002}\f$ and
      \f$M_{0400} = M_{0004}\f$, as set, however small the variance.

    Run from testCase.

    References
    \verbatim
        "Computational Models for Polydisperse Particulate and Multiphase
        Systems"
        D L Marchisio, R O Fox
        Cambridge University Press, 2013

        "A kinetic-based model for polydisperse, high-speed, fluid-particle
        flows"
        R O Fox, J W Posey, R W Houim, F Laurent
        International Journal of Multiphase Flow
        Volume 171, Article 104698, 2024
    \endverbatim

\*---------------------------------------------------------------------------*/

#include <functional>
#include "fvCFD.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "mappedLists.H"
#include "BoltzmannCollision.H"
#include "BGKCollision.H"

using namespace Foam;

typedef populationBalanceSubModels::collisionKernel collisionKernel;
typedef populationBalanceSubModels::collisionKernels::BGKCollision
    BGKCollision;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- BGK kernel with its rates and pair equilibria in reach
class testBGK
:
    public BGKCollision
{
public:

    testBGK
    (
        const dictionary& dict,
        const fvMesh& mesh,
        const velocityQuadratureApproximation& quadrature
    )
    :
        BGKCollision(dict, mesh, quadrature)
    {}

    //- Rate of collision of size i with size j
    scalar rate(const label i, const label j) const
    {
        return Ks_[i][j];
    }

    //- Velocity moments of the equilibrium of the pair (i, j)
    const mappedScalarList& pairEquilibrium
    (
        const label i,
        const label j
    ) const
    {
        return Gs_[i][j];
    }
};


label nChecks = 0;
label nFailed = 0;

void check(const bool passed, const string& what)
{
    nChecks++;

    if (!passed)
    {
        nFailed++;
    }

    Info<< "    " << (passed ? "passed" : "FAILED") << ": " << what.c_str()
        << endl;
}


//- Velocity moment psi_l(u) of orders l
scalar psi(const labelList& l, const vector& u)
{
    scalar p = 1;

    forAll(l, cmpt)
    {
        for (label k = 0; k < l[cmpt]; k++)
        {
            p *= u[cmpt];
        }
    }

    return p;
}


//- Orders of a moment, as (i j k)
string ordersName(const labelList& l)
{
    OStringStream name;
    name<< "(";

    forAll(l, i)
    {
        name<< (i ? " " : "") << l[i];
    }

    name<< ")";

    return name.str();
}


//- Gauss-Legendre nodes and weights on [0, 1]
void gaussLegendre(const label n, scalarList& x, scalarList& w)
{
    x.setSize(n);
    w.setSize(n);

    for (label i = 0; i < n; i++)
    {
        scalar z = Foam::cos(constant::mathematical::pi*(i + 0.75)/(n + 0.5));
        scalar dp = 0;

        for (label iter = 0; iter < 100; iter++)
        {
            scalar p0 = 1;
            scalar p1 = z;

            for (label k = 2; k <= n; k++)
            {
                const scalar p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k;
                p0 = p1;
                p1 = p2;
            }

            dp = n*(z*p1 - p0)/(sqr(z) - 1);

            const scalar dz = p1/dp;
            z -= dz;

            if (mag(dz) < 1e-16)
            {
                break;
            }
        }

        x[i] = 0.5*(1 + z);
        w[i] = 1.0/((1 - sqr(z))*sqr(dp));
    }
}


//- Collision integral I_l(omega, v, g) over the hemisphere ghat.k > 0,
//  (1/pi) int (ghat.k) [psi_l(v - omega (g.k) k) - psi_l(v)] dk, on
//  Gauss-Legendre in ghat.k and the trapezoidal rule in the azimuth
scalar collisionIntegral
(
    const labelList& l,
    const scalar omega,
    const vector& v,
    const vector& g
)
{
    const scalar gMag = mag(g);

    if (gMag < VSMALL)
    {
        return 0;
    }

    const vector e3(g/gMag);
    const vector a(mag(e3.x()) < 0.9 ? vector(1, 0, 0) : vector(0, 1, 0));
    const vector e1((a - (a & e3)*e3)/mag(a - (a & e3)*e3));
    const vector e2(e3 ^ e1);

    scalarList mu;
    scalarList wMu;
    gaussLegendre(12, mu, wMu);

    const label nPhi = 24;
    const scalar dPhi = constant::mathematical::twoPi/nPhi;

    scalar I = 0;

    forAll(mu, q)
    {
        const scalar s = Foam::sqrt(1 - sqr(mu[q]));

        for (label p = 0; p < nPhi; p++)
        {
            const scalar phi = p*dPhi;
            const vector k
            (
                mu[q]*e3 + s*(Foam::cos(phi)*e1 + Foam::sin(phi)*e2)
            );

            I +=
                wMu[q]*dPhi*mu[q]
               *(psi(l, v - omega*gMag*mu[q]*k) - psi(l, v));
        }
    }

    return I/constant::mathematical::pi;
}


//- Set the weights, the velocities and, with a size coordinate, the sizes
//  of the nodes of cell 0: w[s] and u[s] go to the nodes of size s in
//  order, the others are left without weight; every moment field is the
//  moment of the nodes
void setNodes
(
    velocityQuadratureApproximation& quadrature,
    const List<scalarList>& w,
    const List<List<vector>>& u,
    const scalarList& d
)
{
    mappedPtrList<volVelocityNode>& nodes = quadrature.nodes();
    const labelListList& nodeIndexes = quadrature.nodeIndexes();
    const label sizeIndex = nodes[0].sizeIndex();
    const labelList& velocityIndexes = nodes[0].velocityIndexes();

    labelList nSet(w.size(), Zero);

    forAll(nodes, nodei)
    {
        const label s = sizeIndex == -1 ? 0 : nodeIndexes[nodei][sizeIndex];

        volScalarField& wi = nodes[nodei].weight();
        volVectorField& ui = nodes[nodei].velocityAbscissae();

        wi[0] = 0;
        ui[0] = Zero;

        if (s < w.size() && nSet[s] < w[s].size())
        {
            wi[0] = w[s][nSet[s]];
            ui[0] = u[s][nSet[s]];
            nSet[s]++;
        }

        if (sizeIndex != -1)
        {
            volScalarField& di = nodes[nodei].abscissae()[sizeIndex];
            di[0] = d[s];
            di.correctBoundaryConditions();
        }

        wi.correctBoundaryConditions();
        ui.correctBoundaryConditions();
    }

    forAll(quadrature.moments(), mi)
    {
        volVelocityMoment& m = quadrature.moments()[mi];
        const labelList& order = m.cmptOrders();

        scalar moment = 0;

        forAll(nodes, nodei)
        {
            scalar p = nodes[nodei].weight()[0];

            if (sizeIndex != -1)
            {
                p *= pow(nodes[nodei].abscissae()[sizeIndex][0], order[0]);
            }

            forAll(velocityIndexes, cmpt)
            {
                p *=
                    pow
                    (
                        nodes[nodei].velocityAbscissae()[0][cmpt],
                        order[velocityIndexes[cmpt]]
                    );
            }

            moment += p;
        }

        m[0] = moment;
        m.correctBoundaryConditions();
    }
}


//- Mean and covariance of a set of nodes
void meanAndCovariance
(
    const scalarList& w,
    const List<vector>& u,
    vector& U,
    symmTensor& Sigma
)
{
    const scalar n = sum(w);

    U = Zero;

    forAll(w, a)
    {
        U += w[a]*u[a]/n;
    }

    Sigma = Zero;

    forAll(w, a)
    {
        Sigma += w[a]*sqr(u[a] - U)/n;
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar pi = constant::mathematical::pi;


    // Boltzmann, two nodes

    {
        velocityQuadratureApproximation quadrature
        (
            "particles",
            mesh,
            List<supportType>(3, supportType::R)
        );

        const labelListList& orders = quadrature.momentOrders();

        const scalar d = 1e-3;
        const scalarList n({0.1, 0.15});
        const vector va(0.3, -0.2, 0.5);
        const scalar G = 1.2;

        const List<vector> directions
        ({
            vector(1, 1, 1)/Foam::sqrt(3.0),
            vector(1, 0, 0)
        });

        const wordList directionNames({"diagonal", "x"});

        for (const scalar e : scalarList({1.0, 0.8}))
        {
            const scalar omega = 0.5*(1 + e);

            dictionary kernelDict;
            kernelDict.add("collisionKernel", "Boltzmann");
            kernelDict.add("e", e);
            kernelDict.add("d", d);
            kernelDict.add("rho", 2000.0);

            autoPtr<collisionKernel> kernel
            (
                collisionKernel::New(kernelDict, mesh, quadrature)
            );

            forAll(directions, diri)
            {
                Info<< nl << "Boltzmann, e = " << e << ", g along "
                    << directionNames[diri] << endl;

                const List<vector> v({va, va - G*directions[diri]});

                setNodes
                (
                    quadrature,
                    List<scalarList>(1, n),
                    List<List<vector>>(1, v),
                    scalarList()
                );

                kernel->updateCells(0);

                // Carnahan and Starling below the freezing point
                const scalar alpha = sum(n);
                const scalar g0 = (2 - alpha)/(2*pow3(1 - alpha));

                scalarList expected(orders.size(), Zero);
                scalarList computed(orders.size(), Zero);

                // Source of the coefficient of the moments of fourth order
                // with sum_i g_i^4 in place of |g|^4
                scalarList shift(orders.size(), Zero);

                forAll(orders, mi)
                {
                    const labelList& l = orders[mi];

                    forAll(n, a)
                    {
                        forAll(n, b)
                        {
                            const vector g(v[a] - v[b]);

                            expected[mi] +=
                                6*g0/d*n[a]*n[b]*mag(g)
                               *collisionIntegral(l, omega, v[a], g);

                            if (l[0] == 4 || l[1] == 4 || l[2] == 4)
                            {
                                const scalar sumG4 =
                                    pow4(g.x()) + pow4(g.y()) + pow4(g.z());

                                shift[mi] +=
                                    6*g0/d*n[a]*n[b]*mag(g)
                                   *pow4(omega)/80*(sumG4 - sqr(magSqr(g)));
                            }
                        }
                    }

                    computed[mi] = kernel->explicitCollisionSource(l, 0);
                }

                // Error relative to the size of a source of the order of
                // the moment, (6 g0/d) n_a n_b |g| (|g| + |v_a| + |v_b|)^p:
                // the sources of mass and momentum are nil
                scalar error = 0;
                scalar error4 = 0;
                scalar scale4 = 0;
                scalar shift4 = 0;

                forAll(orders, mi)
                {
                    const label p = sum(orders[mi]);
                    const scalar gMag = mag(v[0] - v[1]);

                    const scalar scale =
                        6*g0/d*n[0]*n[1]*gMag
                       *pow(gMag + mag(v[0]) + mag(v[1]), p);

                    const scalar relError =
                        mag(computed[mi] - expected[mi])/scale;

                    if (p == 4)
                    {
                        error4 = max(error4, relError);
                        scale4 = scale;
                        shift4 = max(shift4, mag(shift[mi]));

                        Info<< "    C" << ordersName(orders[mi]).c_str()
                            << " = " << computed[mi] << ", expected "
                            << expected[mi] << endl;
                    }
                    else
                    {
                        error = max(error, relError);
                    }
                }

                Info<< "    relative error, fourth order = " << error4 << nl
                    << "    relative error, orders 0 to 3 = " << error << nl
                    << "    relative shift with sum_i g_i^4 = "
                    << shift4/scale4 << endl;

                check
                (
                    error4 < 1e-10,
                    "sources of (4 0 0), (0 4 0), (0 0 4): the collision "
                    "integral"
                );

                check
                (
                    error < 1e-10,
                    "sources of the moments of orders 0 to 3: the collision "
                    "integral"
                );

                // Along the diagonal the form with sum_i g_i^4 is off by more
                // than 1e4 times the tolerance; along x the two are the same
                if (diri == 0)
                {
                    check
                    (
                        shift4/scale4 > 1e-6,
                        "sum_i g_i^4 in place of |g|^4 told apart"
                    );
                }
            }
        }
    }


    // BGK and esBGK without a size coordinate, the implicit step

    for (const label nD : labelList({3, 2}))
    {
        velocityQuadratureApproximation quadrature
        (
            nD == 3 ? "particles" : "planar",
            mesh,
            List<supportType>(3, supportType::R)
        );

        volVelocityMomentFieldSet& moments = quadrature.moments();
        const labelListList& orders = quadrature.momentOrders();

        const scalar d = 1e-3;
        const scalarList w({0.05, 0.08, 0.04, 0.06});
        const List<vector> u
        ({
            vector(0.9, -0.2, 0.1),
            vector(-0.4, 0.5, 0.3),
            vector(0.2, 0.7, -0.6),
            vector(-0.3, -0.1, 0.8)
        });

        symmTensor I(Zero);
        I.xx() = 1;
        I.yy() = 1;

        if (nD == 3)
        {
            I.zz() = 1;
        }

        // Orders of the moment of order one along cmpt, and of the moment
        // of order one along each of cmpt1 and cmpt2
        auto order1 = [&](const label cmpt)
        {
            labelList o(nD, Zero);
            o[cmpt] = 1;
            return o;
        };

        auto order2 = [&](const label cmpt1, const label cmpt2)
        {
            labelList o(nD, Zero);
            o[cmpt1]++;
            o[cmpt2]++;
            return o;
        };

        // Mean velocity and covariance of the moments of cell 0
        auto meanAndCovariance = [&](vector& U, symmTensor& sigma)
        {
            const scalar m0 = moments[0][0];

            U = Zero;
            sigma = Zero;

            for (label i = 0; i < nD; i++)
            {
                U[i] = moments(order1(i))[0]/m0;
            }

            for (label i = 0; i < nD; i++)
            {
                for (label j = i; j < nD; j++)
                {
                    const scalar c =
                        moments(order2(i, j))[0]/m0 - U[i]*U[j];

                    if (i == 0 && j == 0) sigma.xx() = c;
                    if (i == 0 && j == 1) sigma.xy() = c;
                    if (i == 0 && j == 2) sigma.xz() = c;
                    if (i == 1 && j == 1) sigma.yy() = c;
                    if (i == 1 && j == 2) sigma.yz() = c;
                    if (i == 2 && j == 2) sigma.zz() = c;
                }
            }
        };

        // Central moment of a Gaussian of covariance lambda, of the
        // components listed: the sum over the pairings (Isserlis)
        std::function<scalar(const labelList&, const tensor&)> central =
            [&](const labelList& c, const tensor& lambda) -> scalar
        {
            if (c.size() == 0)
            {
                return 1;
            }

            if (c.size() % 2)
            {
                return 0;
            }

            scalar sum = 0;

            for (label k = 1; k < c.size(); k++)
            {
                labelList rest(c.size() - 2);
                label n = 0;

                for (label l = 1; l < c.size(); l++)
                {
                    if (l != k)
                    {
                        rest[n++] = c[l];
                    }
                }

                sum += lambda(c[0], c[k])*central(rest, lambda);
            }

            return sum;
        };

        // Moment of given orders of a Gaussian of weight m0, mean U and
        // covariance lambda
        auto gaussian = [&]
        (
            const labelList& order,
            const scalar m0,
            const vector& U,
            const symmTensor& lambda
        )
        {
            labelList c;

            forAll(order, cmpt)
            {
                for (label k = 0; k < order[cmpt]; k++)
                {
                    c.append(cmpt);
                }
            }

            const tensor L(lambda);
            scalar sum = 0;

            // Each component is taken from the mean or from the deviation
            for (label mask = 0; mask < (1 << c.size()); mask++)
            {
                scalar mean = 1;
                labelList dev;

                forAll(c, k)
                {
                    if (mask & (1 << k))
                    {
                        dev.append(c[k]);
                    }
                    else
                    {
                        mean *= U[c[k]];
                    }
                }

                sum += mean*central(dev, L);
            }

            return m0*sum;
        };

        for (const word& kernelName : wordList({"BGK", "esBGK"}))
        {
            const bool es = kernelName == "esBGK";
            const scalar e = es ? 0.8 : 1.0;
            const scalar b = es ? -0.2 : 1.0;
            const scalar tauBGK = 2e-3;

            dictionary kernelDict;
            kernelDict.add("collisionKernel", kernelName);
            kernelDict.add("d", d);
            kernelDict.add("rho", 2000.0);

            if (es)
            {
                kernelDict.add("e", e);
                kernelDict.add("b", b);
            }
            else
            {
                kernelDict.add
                (
                    "tau",
                    dimensionedScalar("tau", dimTime, tauBGK)
                );
            }

            autoPtr<collisionKernel> kernel
            (
                collisionKernel::New(kernelDict, mesh, quadrature)
            );

            // Coefficients of the covariance of the equilibrium,
            // a1 Theta I + b1 sigma: BGK is a1 = 1, b1 = 0
            const scalar omega = 0.5*(1 + e);
            const scalar a1 = es ? (1 - b)*sqr(omega) : 1.0;
            const scalar b1 = es ? a1 - 2*(1 - b)*omega + 1 : 0.0;

            for (const scalar r : scalarList({0.1, 1.0, 10.0, 1e6}))
            {
                setNodes
                (
                    quadrature,
                    List<scalarList>(1, w),
                    List<List<vector>>(1, u),
                    scalarList()
                );

                scalarList mStar(moments.size());

                forAll(moments, mi)
                {
                    mStar[mi] = moments[mi][0];
                }

                const scalar m0 = moments[0][0];

                vector U0;
                symmTensor sigma0;
                meanAndCovariance(U0, sigma0);

                const scalar Theta0 = tr(sigma0)/nD;

                // Time scale of esBGK on the temperature before the step
                const scalar tau =
                    es
                  ? Foam::sqrt(pi)*d
                   /(12*collisionKernel::g0(m0)*m0*Foam::sqrt(Theta0))
                  : tauBGK;

                kernel->relax(moments, r*tau);

                vector U;
                symmTensor sigma;
                meanAndCovariance(U, sigma);

                const scalar ThetaExact = Theta0/(1 + r*(1 - a1 - b1));
                const symmTensor sigmaExact
                (
                    (sigma0 + r*a1*ThetaExact*I)/(1 + r*(1 - b1))
                );
                const symmTensor lambda(a1*ThetaExact*I + b1*sigmaExact);

                const scalar errorTheta =
                    mag(tr(sigma)/nD - ThetaExact)/Theta0;
                const scalar errorSigma =
                    cmptMax(cmptMag(sigma - sigmaExact))/Theta0;

                // Every moment against the mean of the transported one and
                // of that of the Gaussian of the end of the step
                bool conserved = true;
                scalar errorMoments = 0;

                forAll(moments, mi)
                {
                    if (sum(orders[mi]) < 2)
                    {
                        conserved =
                            conserved && moments[mi][0] == mStar[mi];

                        continue;
                    }

                    const scalar exact =
                        (mStar[mi] + r*gaussian(orders[mi], m0, U0, lambda))
                       /(1 + r);

                    errorMoments =
                        max
                        (
                            errorMoments,
                            mag(moments[mi][0] - exact)
                           /(m0*Foam::pow(Theta0, scalar(0.5*sum(orders[mi]))))
                        );
                }

                Info<< nl << kernelName << " implicit, " << nD
                    << " velocity components, dt/tau = " << r << nl
                    << "    Theta/Theta* = " << tr(sigma)/nD/Theta0
                    << ", exact " << ThetaExact/Theta0 << nl
                    << "    error of the covariance = " << errorSigma << nl
                    << "    error of the moments of order two to four = "
                    << errorMoments << endl;

                check
                (
                    conserved,
                    "the number and the momentum are not changed"
                );

                check
                (
                    errorTheta < 1e-12,
                    es
                  ? "the temperature decays as the implicit step of the "
                    "energy"
                  : "the temperature is conserved"
                );

                check
                (
                    errorSigma < 1e-12,
                    "the covariance is that of the implicit step"
                );

                check
                (
                    errorMoments < 1e-12,
                    "the moments of order two to four are those of the "
                    "implicit step"
                );
            }

            // A cell that carries no particles, and one below minM0, at
            // a large dt/tau
            for (const scalar scale : scalarList({0.0, 1e-12}))
            {
                scalarList wScaled(w);

                forAll(wScaled, i)
                {
                    wScaled[i] *= scale;
                }

                setNodes
                (
                    quadrature,
                    List<scalarList>(1, wScaled),
                    List<List<vector>>(1, u),
                    scalarList()
                );

                scalarList mStar(moments.size());

                forAll(moments, mi)
                {
                    mStar[mi] = moments[mi][0];
                }

                kernel->relax(moments, 1.0);

                bool unchanged = true;

                forAll(moments, mi)
                {
                    unchanged = unchanged && moments[mi][0] == mStar[mi];
                }

                Info<< nl << kernelName << " implicit, " << nD
                    << " velocity components, weights x " << scale << endl;

                check
                (
                    unchanged,
                    "a cell that holds less than minM0 is not relaxed"
                );
            }
        }
    }


    // BGK with a size coordinate

    velocityQuadratureApproximation quadrature
    (
        "sized",
        mesh,
        List<supportType>(4, supportType::R)
    );

    const labelListList& orders = quadrature.momentOrders();

    // Velocity nodes of a population, not Maxwellian
    const scalarList wP({0.03, 0.05, 0.04, 0.06});
    const List<vector> uP
    ({
        vector(0.4, -0.1, 0.2),
        vector(-0.3, 0.5, 0.1),
        vector(0.1, 0.2, -0.6),
        vector(-0.2, -0.3, 0.3)
    });

    // split

    {
        Info<< nl << "BGK, one size split into two" << endl;

        const scalar d = 1e-3;

        dictionary kernelDict;
        kernelDict.add("collisionKernel", "BGK");
        kernelDict.add("rhos", scalarList({2000.0, 2000.0}));

        testBGK kernel(kernelDict, mesh, quadrature);

        setNodes
        (
            quadrature,
            List<scalarList>({wP, scalarList()}),
            List<List<vector>>({uP, List<vector>()}),
            scalarList({d, d})
        );

        kernel.updateCells(0);

        scalarList one(orders.size());

        forAll(orders, mi)
        {
            one[mi] = kernel.explicitCollisionSource(orders[mi], 0);
        }

        setNodes
        (
            quadrature,
            List<scalarList>({0.5*wP, 0.5*wP}),
            List<List<vector>>({uP, uP}),
            scalarList({d, d})
        );

        kernel.updateCells(0);

        // Error relative to the largest source of a moment of no size,
        // times d^k for a moment of order k in size: the moments of the
        // size alone have no source
        scalar scale = 0;

        forAll(orders, mi)
        {
            if (orders[mi][0] == 0)
            {
                scale = max(scale, mag(one[mi]));
            }
        }

        scalar error = 0;

        forAll(orders, mi)
        {
            const scalar two = kernel.explicitCollisionSource(orders[mi], 0);

            error =
                max
                (
                    error,
                    mag(two - one[mi])/(scale*pow(d, orders[mi][0]))
                );
        }

        const labelList o0200({0, 2, 0, 0});

        Info<< "    C" << ordersName(o0200).c_str() << " = "
            << kernel.explicitCollisionSource(o0200, 0)
            << ", one size " << one[orders.find(o0200)] << nl
            << "    relative difference = " << error << endl;

        check
        (
            scale > 0 && error < 1e-12,
            "the sources of the two halves sum to those of the whole"
        );
    }


    // rates

    {
        Info<< nl << "BGK, rates of two sizes" << endl;

        const scalarList d({1e-3, 2e-3});

        dictionary kernelDict;
        kernelDict.add("collisionKernel", "BGK");
        kernelDict.add("rhos", scalarList({2000.0, 2000.0}));

        testBGK kernel(kernelDict, mesh, quadrature);

        // Size 0 the population above, size 1 another one, moved
        const scalarList w1({0.05, 0.07, 0.03});
        const List<vector> u1
        ({
            vector(1.0, 0.2, -0.1),
            vector(0.6, -0.4, 0.3),
            vector(0.8, 0.1, 0.5)
        });

        vector U0, U1;
        symmTensor Sigma0, Sigma1;
        meanAndCovariance(wP, uP, U0, Sigma0);
        meanAndCovariance(w1, u1, U1, Sigma1);

        const scalarList Theta({tr(Sigma0)/3, tr(Sigma1)/3});

        // Rates of the sizes scaled by f0 and f1
        auto expectedRate = [&]
        (
            const label i,
            const label j,
            const scalarList& alphas
        )
        {
            const scalar alpha = alphas[0] + alphas[1];
            const scalar d32 = alpha/(alphas[0]/d[0] + alphas[1]/d[1]);
            const scalar gij = collisionKernel::g0Pair(alpha, d32, d[i], d[j]);
            const scalar dij = 0.5*(d[i] + d[j]);
            const scalar chi = dij/d[j];
            const scalar E =
                Theta[i] + Theta[j]
              + (i == j ? scalar(0) : magSqr(U0 - U1)/3);

            return
                24*gij*alphas[j]*pow3(chi)*Foam::sqrt(E)
               /(Foam::sqrt(2*pi)*dij);
        };

        auto gPair = [&](const scalarList& alphas)
        {
            const scalar alpha = alphas[0] + alphas[1];
            const scalar d32 = alpha/(alphas[0]/d[0] + alphas[1]/d[1]);

            return collisionKernel::g0Pair(alpha, d32, d[0], d[1]);
        };

        const List<Vector2D<scalar>> factors
        ({
            Vector2D<scalar>(1, 1),
            Vector2D<scalar>(1.6, 1),
            Vector2D<scalar>(1, 1.6)
        });

        scalarList kappa01(factors.size());
        scalarList g01(factors.size());
        scalar error = 0;

        forAll(factors, fi)
        {
            const scalar f0 = factors[fi].x();
            const scalar f1 = factors[fi].y();

            setNodes
            (
                quadrature,
                List<scalarList>({f0*wP, f1*w1}),
                List<List<vector>>({uP, u1}),
                d
            );

            kernel.updateCells(0);

            const scalarList alphas({f0*sum(wP), f1*sum(w1)});

            for (label i = 0; i < 2; i++)
            {
                for (label j = 0; j < 2; j++)
                {
                    const scalar expected = expectedRate(i, j, alphas);

                    error =
                        max(error, mag(kernel.rate(i, j) - expected)/expected);

                    Info<< "    alpha_0 = " << alphas[0] << ", alpha_1 = "
                        << alphas[1] << ", kappa_" << i << j
                        << " = " << kernel.rate(i, j) << ", expected "
                        << expected << endl;
                }
            }

            kappa01[fi] = kernel.rate(0, 1);
            g01[fi] = gPair(alphas);
        }

        check
        (
            error < 1e-12,
            "kappa_ij = 24 g_ij alpha_j chi^3 sqrt(E_ij)/(sqrt(2 pi) d_ij)"
        );

        const scalar changeI = (kappa01[1]/g01[1])/(kappa01[0]/g01[0]) - 1;
        const scalar changeJ = (kappa01[2]/g01[2])/(kappa01[0]/g01[0]) - 1.6;

        Info<< "    kappa_01/g_01 with alpha_0 x 1.6, change = " << changeI
            << nl
            << "    kappa_01/g_01 with alpha_1 x 1.6, ratio - 1.6 = "
            << changeJ << endl;

        check
        (
            mag(changeI) < 1e-12,
            "kappa_01/g_01 does not depend on alpha_0"
        );

        check(mag(changeJ) < 1e-12, "kappa_01/g_01 is linear in alpha_1");
    }


    // cold streams

    {
        Info<< nl << "BGK, two cold streams of equal mass" << endl;

        // Diameters of ratio 2 and densities of ratio 1/8: equal masses
        const scalarList d({1e-3, 2e-3});

        dictionary kernelDict;
        kernelDict.add("collisionKernel", "BGK");
        kernelDict.add("rhos", scalarList({8000.0, 1000.0}));

        testBGK kernel(kernelDict, mesh, quadrature);

        const vector U0(0.4, -0.1, 0.2);
        const vector g(0.9, 0.3, -0.5);
        const vector U1(U0 - g);

        setNodes
        (
            quadrature,
            List<scalarList>({scalarList(1, 0.1), scalarList(1, 0.15)}),
            List<List<vector>>({List<vector>(1, U0), List<vector>(1, U1)}),
            d
        );

        kernel.updateCells(0);

        const symmTensor expected(0.25*sqr(g) + magSqr(g)/12*symmTensor::I);

        // Unit vector normal to g
        const vector t
        (
            (vector(0, 1, 0) - (vector(0, 1, 0) & g)*g/magSqr(g))
           /mag(vector(0, 1, 0) - (vector(0, 1, 0) & g)*g/magSqr(g))
        );

        scalar error = 0;

        const List<vector> Us({U0, U1});

        for (label i = 0; i < 2; i++)
        {
            const label j = 1 - i;
            const mappedScalarList& Gij = kernel.pairEquilibrium(i, j);
            const vector& U = Us[i];

            const scalar G0 = Gij(0, 0, 0);
            const vector G1(Gij(1, 0, 0), Gij(0, 1, 0), Gij(0, 0, 1));
            const symmTensor G2
            (
                Gij(2, 0, 0), Gij(1, 1, 0), Gij(1, 0, 1),
                Gij(0, 2, 0), Gij(0, 1, 1),
                Gij(0, 0, 2)
            );

            // Second moment about the velocity of size i
            const symmTensor M2
            (
                G2 - symm(U*G1) - symm(G1*U) + G0*sqr(U)
            );

            Info<< "    pair (" << i << " " << j << "): second moment "
                << M2 << nl
                << "        expected " << expected << nl
                << "        transverse to g " << (t & M2 & t)
                << ", expected " << magSqr(g)/12 << endl;

            error = max(error, mag(G0 - 1));
            error = max(error, mag(G1 - 0.5*(U0 + U1))/mag(g));
            error = max(error, mag(M2 - expected)/magSqr(g));
        }

        check
        (
            error < 1e-12,
            "pair equilibrium of the cold streams: mean (U_0 + U_1)/2, "
            "second moment g g/4 + |g|^2 I/12"
        );
    }


    // the riser's cell

    {
        Info<< nl << "Boltzmann, two cold streams of two sizes, the cell of"
            << " the riser" << endl;

        // Two sizes of the riser, each at rest across the pipe, x and z,
        // and at its own velocity along it, y
        const scalarList d({1.85e-4, 1.2e-4});

        dictionary kernelDict;
        kernelDict.add("collisionKernel", "Boltzmann");
        kernelDict.add("e", 0.97);
        kernelDict.add("minD", 1e-6);
        kernelDict.add("rhos", scalarList({2500.0, 2500.0}));

        autoPtr<collisionKernel> kernel
        (
            collisionKernel::New(kernelDict, mesh, quadrature)
        );

        setNodes
        (
            quadrature,
            List<scalarList>({scalarList(1, 0.015), scalarList(1, 0.015)}),
            List<List<vector>>
            ({
                List<vector>(1, vector(0, -2.777e-4, 0)),
                List<vector>(1, vector(0, 7.094e-4, 0))
            }),
            d
        );

        kernel->updateCells(0);

        scalarList m(orders.size());
        scalarList S(orders.size());

        forAll(orders, mi)
        {
            m[mi] = quadrature.moments()[mi][0];
            S[mi] = kernel->explicitCollisionSource(orders[mi], 0);
        }

        const label x2 = orders.find(labelList({0, 2, 0, 0}));
        const label z2 = orders.find(labelList({0, 0, 0, 2}));
        const label x4 = orders.find(labelList({0, 4, 0, 0}));
        const label z4 = orders.find(labelList({0, 0, 0, 4}));

        Info<< "    C(0 2 0 0) = " << S[x2] << ", C(0 0 0 2) = " << S[z2]
            << nl
            << "    C(0 4 0 0) = " << S[x4] << ", C(0 0 0 4) = " << S[z4]
            << endl;

        // One explicit step of the source. The variance it gives the
        // directions across the pipe, 4.4e-16 m2/s2 at 1e-8 s, is the whole
        // of their second moment, and is kept: the moments come back from
        // the nodes as set, and equal in x and z. They are the moments of
        // nodes, reproduced to the round-off of the conditional solve on
        // the sizes and of the inversion, 1e-15 of each, checked to 1e-12
        for (const scalar dt : {1e-8, 1e-12})
        {
            forAll(orders, mi)
            {
                quadrature.moments()[mi].primitiveFieldRef() =
                    m[mi] + dt*S[mi];

                quadrature.moments()[mi].correctBoundaryConditions();
            }

            quadrature.updateQuadrature();
            quadrature.updateMoments();

            const labelList is({x2, x4});
            const labelList js({z2, z4});

            scalar error = 0;

            forAll(is, k)
            {
                const label i = is[k];
                const label j = js[k];

                const scalar setI = m[i] + dt*S[i];
                const scalar setJ = m[j] + dt*S[j];
                const scalar returnedI = quadrature.moments()[i][0];
                const scalar returnedJ = quadrature.moments()[j][0];

                Info<< "    dt = " << dt << ": M"
                    << ordersName(orders[i]).c_str()
                    << " = " << returnedI << ", set " << setI << "; M"
                    << ordersName(orders[j]).c_str() << " = " << returnedJ
                    << ", set " << setJ << endl;

                const scalar scale = max(mag(setI), mag(setJ));

                error = max(error, mag(returnedI - setI)/scale);
                error = max(error, mag(returnedJ - setJ)/scale);
                error = max(error, mag(returnedI - returnedJ)/scale);
            }

            Info<< "    relative error = " << error << endl;

            check
            (
                error < 1e-12,
                "one step of " + Foam::name(dt) + " s: M(0 2 0 0) and "
                "M(0 0 0 2), M(0 4 0 0) and M(0 0 0 4), equal and as set"
            );
        }
    }

    Info<< nl << nChecks - nFailed << " of " << nChecks << " checks passed"
        << nl << endl;

    if (nFailed)
    {
        FatalErrorInFunction
            << nFailed << " checks failed" << exit(FatalError);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
