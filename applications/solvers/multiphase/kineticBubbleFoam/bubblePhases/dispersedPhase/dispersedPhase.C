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

#include "dispersedPhase.H"
#include "surfaceInterpolationScheme.H"
#include "fvcFlux.H"
#include "fvcGrad.H"
#include "fvcSurfaceIntegrate.H"
#include "surfaceInterpolate.H"
#include "mathematicalConstants.H"
#include "rhoReactionThermo.H"
#include "BasicChemistryModel.H"
#include "pairInfo.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{
    //- The values of a field and of every old time it keeps, internal and
    //  on the boundary
    struct fieldLevels
    {
        Foam::List<Foam::scalarField> internal;
        Foam::List<Foam::List<Foam::scalarField>> boundary;
    };

    //- Save the values of a field and of its old times
    fieldLevels saveLevels(const Foam::volScalarField& f)
    {
        const Foam::label n = f.nOldTimes() + 1;

        fieldLevels levels;
        levels.internal.setSize(n);
        levels.boundary.setSize(n);

        const Foam::volScalarField* level = &f;

        for (Foam::label i = 0; i < n; i++)
        {
            levels.internal[i] = level->primitiveField();
            levels.boundary[i].setSize(level->boundaryField().size());

            forAll(level->boundaryField(), patchi)
            {
                levels.boundary[i][patchi] = level->boundaryField()[patchi];
            }

            if (i + 1 < n)
            {
                level = &level->oldTime();
            }
        }

        return levels;
    }

    //- Give a field and its old times back the values saved
    void restoreLevels(Foam::volScalarField& f, const fieldLevels& levels)
    {
        Foam::volScalarField* level = &f;

        forAll(levels.internal, i)
        {
            level->primitiveFieldRef() = levels.internal[i];

            forAll(levels.boundary[i], patchi)
            {
                level->boundaryFieldRef()[patchi] == levels.boundary[i][patchi];
            }

            if (i + 1 < levels.internal.size())
            {
                level = &level->oldTime();
            }
        }
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dispersedPhase::sizeMeasure
Foam::dispersedPhase::calcSizeMeasure() const
{
    const volVelocityNode& node = quadrature_.nodes()[0];

    if (node.weight().dimensions() != inv(dimVolume))
    {
        FatalErrorInFunction
            << "The weights of the quadrature of phase " << name_
            << " have dimensions " << node.weight().dimensions()
            << "." << nl
            << "    They must be number densities, "
            << inv(dimVolume) << ", which the volume fraction of a node "
            << "is built on." << nl
            << exit(FatalError);
    }

    const dimensionSet& sizeDims =
        node.abscissae()[sizeIndex_].dimensions();

    if (sizeDims == dimMass)
    {
        return sizeMeasure::mass;
    }

    if (sizeDims == dimVolume)
    {
        return sizeMeasure::volume;
    }

    if (sizeDims != dimLength)
    {
        FatalErrorInFunction
            << "The size of the quadrature of phase " << name_
            << " has dimensions " << sizeDims << ", which are not those "
            << "of a mass, a volume or a length." << nl
            << exit(FatalError);
    }

    return sizeMeasure::length;
}


Foam::label Foam::dispersedPhase::calcEnthalpyIndex() const
{
    const volVelocityNode& node = quadrature_.nodes()[0];
    const labelList& scalarIndexes = node.scalarIndexes();

    if (scalarIndexes.size() <= 1)
    {
        return -1;
    }

    // The abscissae hold the scalars in their order: the size, then the
    // enthalpy, then the species
    const label enthalpyIndex = scalarIndexes[0] == sizeIndex_ ? 1 : 0;

    const dimensionSet& dims =
        node.abscissae()[enthalpyIndex].dimensions();

    if (dims != dimEnergy/dimMass)
    {
        FatalErrorInFunction
            << "The scalar the quadrature of phase " << name_ << " carries "
            << "besides the size has dimensions " << dims << "." << nl
            << "    It has to be the enthalpy of the bubbles per unit mass, "
            << dimEnergy/dimMass << "." << nl
            << exit(FatalError);
    }

    return enthalpyIndex;
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::bubbleVolume
(
    const volScalarField& size,
    const volScalarField& rho
) const
{
    const volScalarField x
    (
        Foam::max(size, dimensionedScalar(size.dimensions(), 0))
    );

    switch (sizeMeasure_)
    {
        case sizeMeasure::mass:
        {
            return x/rho;
        }

        case sizeMeasure::volume:
        {
            return tmp<volScalarField>::New(x);
        }

        case sizeMeasure::length:
        {
            return constant::mathematical::pi/6.0*pow3(x);
        }
    }

    return tmp<volScalarField>::New(x);
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::bubbleDiameter
(
    const volScalarField& size,
    const volScalarField& rho
) const
{
    if (sizeMeasure_ == sizeMeasure::length)
    {
        return Foam::max(size, dimensionedScalar(dimLength, 0));
    }

    return cbrt(6.0*bubbleVolume(size, rho)/constant::mathematical::pi);
}


void Foam::dispersedPhase::nodeComposition
(
    const label nodei,
    const label i,
    const label patchi,
    scalarField& Y
) const
{
    const volVelocityNode& node = quadrature_.nodes()[nodei];

    Y.setSize(composition_->species().size());

    scalar sumY = 0;

    forAll(Y, j)
    {
        const volScalarField& Yj = node.abscissae()[speciesIndex_ + j];

        const scalar value =
            patchi == -1 ? Yj[i] : Yj.boundaryField()[patchi][i];

        Y[j] = Foam::min(Foam::max(value, scalar(0)), scalar(1));
        sumY += Y[j];
    }

    if (sumY > VSMALL)
    {
        Y /= sumY;
    }
    else
    {
        Y = 1.0/scalar(Y.size());
    }
}


Foam::scalar Foam::dispersedPhase::mixtureHs
(
    const scalarField& Y,
    const scalar p,
    const scalar T
) const
{
    scalar h = 0;

    forAll(Y, j)
    {
        h += Y[j]*composition_->Hs(j, p, T);
    }

    return h;
}


Foam::scalar Foam::dispersedPhase::mixtureCp
(
    const scalarField& Y,
    const scalar p,
    const scalar T
) const
{
    scalar Cp = 0;

    forAll(Y, j)
    {
        Cp += Y[j]*composition_->Cp(j, p, T);
    }

    return Cp;
}


Foam::scalar Foam::dispersedPhase::mixtureRho
(
    const scalarField& Y,
    const scalar p,
    const scalar T
) const
{
    // Amagat's law: the specific volume of the mixture is the sum of those
    // of the species weighted by their mass fractions
    scalar v = 0;

    forAll(Y, j)
    {
        if (Y[j] > 0)
        {
            v += Y[j]/composition_->rho(j, p, T);
        }
    }

    return 1/v;
}


Foam::scalar Foam::dispersedPhase::mixtureT
(
    const scalarField& Y,
    const scalar h,
    const scalar p,
    const scalar T0
) const
{
    scalar T = T0;

    for (label iter = 0; iter < 100; iter++)
    {
        const scalar dT = (h - mixtureHs(Y, p, T))/mixtureCp(Y, p, T);

        T += dT;

        if (mag(dT) <= 1e-12*T)
        {
            return T;
        }
    }

    FatalErrorInFunction
        << "The temperature of a node of phase " << name_ << " at the "
        << "enthalpy " << h << " J/kg did not converge from " << T0 << " K."
        << nl << exit(FatalError);

    return T;
}


Foam::scalar Foam::dispersedPhase::laplacePressureOf
(
    const scalar size,
    const scalar rho
) const
{
    if (!laplacePressure_ || size <= 0)
    {
        return 0;
    }

    scalar d = 0;

    switch (sizeMeasure_)
    {
        case sizeMeasure::mass:
        {
            if (rho <= 0)
            {
                return 0;
            }

            d = Foam::cbrt(6.0*size/(constant::mathematical::pi*rho));
            break;
        }

        case sizeMeasure::volume:
        {
            d = Foam::cbrt(6.0*size/constant::mathematical::pi);
            break;
        }

        case sizeMeasure::length:
        {
            d = size;
            break;
        }
    }

    // The diameter of the curvature is bounded below by minD, as that of
    // the forces is: a node below it is removed, and what is left of one in
    // a cell is not put at tens of bars
    return 4.0*sigma_/Foam::max(d, minD_.value());
}


Foam::scalar Foam::dispersedPhase::pressureInside
(
    const scalar p,
    const scalar d
) const
{
    if (!laplacePressure_)
    {
        return p;
    }

    return p + 4.0*sigma_/Foam::max(d, minD_.value());
}


Foam::scalar Foam::dispersedPhase::nodeRho
(
    const scalar size,
    const scalar p,
    const scalar rho0,
    const std::function<scalar(scalar)>& rhoAt
) const
{
    if (!laplacePressure_)
    {
        return rhoAt(p);
    }

    // The fixed point of the density at the pressure inside the bubbles,
    // whose diameter depends on the density through their mass. For a
    // perfect gas the map contracts by (4 sigma/d)/(3 p_in), a third of the
    // share of the Laplace pressure in the pressure inside, so from the
    // density of the step before one or two iterations converge; the first
    // step starts from the density at p. A fixed point that reaches
    // laplaceMaxIter unconverged is counted, for the warning of
    // correctNodeThermo
    scalar rho = rho0 > 0 ? rho0 : rhoAt(p);
    scalar change = GREAT;
    bool converged = false;

    for (label iter = 0; iter < laplaceMaxIter_; iter++)
    {
        const scalar rhoNew = rhoAt(p + laplacePressureOf(size, rho));

        change = mag(rhoNew - rho)/Foam::max(rhoNew, VSMALL);
        converged = mag(rhoNew - rho) <= laplaceTolerance_*rhoNew;

        rho = rhoNew;

        if (converged)
        {
            break;
        }
    }

    if (!converged)
    {
        nRhoUnconverged_++;
        rhoChangeMax_ = Foam::max(rhoChangeMax_, change);
    }

    return rho;
}


void Foam::dispersedPhase::nodeRhoEoS
(
    const scalarField& w,
    const scalarField& size,
    const scalarField& p,
    const scalarField& T,
    const labelList& cells,
    scalarField& rho
) const
{
    if (!laplacePressure_)
    {
        rho = thermo_->rhoEoS(p, T, cells);
        return;
    }

    // The fixed point of nodeRho for every cell at once, to a relative
    // change of laplaceTolerance in every cell; a cell where the node has
    // no weight is at p
    scalarField pIn(p);

    if (rho.size() && Foam::min(rho) <= 0)
    {
        rho = thermo_->rhoEoS(p, T, cells);
    }

    scalar change = GREAT;

    for (label iter = 0; iter < laplaceMaxIter_; iter++)
    {
        forAll(pIn, i)
        {
            pIn[i] = p[i] + (w[i] > 0 ? laplacePressureOf(size[i], rho[i]) : 0);
        }

        const scalarField rhoNew(thermo_->rhoEoS(pIn, T, cells));

        change = 0;

        forAll(rho, i)
        {
            change =
                Foam::max
                (
                    change,
                    mag(rhoNew[i] - rho[i])/Foam::max(rhoNew[i], VSMALL)
                );
        }

        rho = rhoNew;

        if (change <= laplaceTolerance_)
        {
            break;
        }
    }

    if (change > laplaceTolerance_)
    {
        nRhoUnconverged_++;
        rhoChangeMax_ = Foam::max(rhoChangeMax_, change);
    }
}


void Foam::dispersedPhase::checkMomentsCurrent(const char* what) const
{
    // An exchange changes the nodes and leaves the moments to be rebuilt
    // from them; an inversion of the moments before that would discard what
    // the nodes received, the mass and the energy the liquid gave them
    if (nodesAhead_)
    {
        FatalErrorInFunction
            << "The nodes of phase " << name_ << " hold changes of an "
            << "exchange their moments do not: " << what << " would discard "
            << "them. The moments are rebuilt first (exchangeHeat, react, "
            << "correctMoments)." << nl
            << exit(FatalError);
    }
}


void Foam::dispersedPhase::nodeRangeError
(
    const label nodei,
    const label celli,
    const scalar hMin,
    const scalar hMax,
    const scalarField& Y
) const
{
    const volVelocityNode& node = quadrature_.nodes()[nodei];

    OStringStream composition;

    if (Y.size())
    {
        composition << ", composition = " << Y;
    }

    OStringStream others;

    forAll(quadrature_.nodes(), nodej)
    {
        const volVelocityNode& nodeOther = quadrature_.nodes()[nodej];

        others
            << "        node " << nodej << ": weight "
            << nodeOther.weight()[celli] << ", mass "
            << nodeOther.abscissae()[sizeIndex_][celli] << ", enthalpy "
            << nodeOther.abscissae()[enthalpyIndex_][celli] << ", velocity "
            << nodeOther.velocityAbscissae()[celli] << nl;
    }

    OStringStream moments;

    forAll(quadrature_.moments(), mi)
    {
        moments
            << "        " << quadrature_.moments()[mi].name() << " "
            << quadrature_.moments()[mi][celli] << nl;
    }

    FatalErrorInFunction
        << "Node " << nodei << " of phase " << name_ << " in cell " << celli
        << " at " << this->mesh().C()[celli] << " outside the temperature "
        << "range of the thermo of the gas, TMin = " << TMin_ << " K, TMax = "
        << TMax_ << " K" << nl
        << "    enthalpy = " << node.abscissae()[enthalpyIndex_][celli]
        << " J/kg, at TMin = " << hMin << " J/kg, at TMax = " << hMax
        << " J/kg, p = " << thermo_->p()[celli] << " Pa" << nl
        << "    weight = " << node.weight()[celli] << ", mass = "
        << node.abscissae()[sizeIndex_][celli] << composition.str().c_str()
        << nl
        << "    nodes of the cell:" << nl << others.str().c_str()
        << "    moments of the cell:" << nl << moments.str().c_str()
        << "    TMin and TMax are entries of phase " << name_ << " in "
        << "constant/phaseProperties" << nl
        << exit(FatalError);
}


void Foam::dispersedPhase::warnNodeRho() const
{
    if (!laplacePressure_)
    {
        return;
    }

    const label nUnconverged = returnReduce(nRhoUnconverged_, sumOp<label>());

    if (nUnconverged > 0)
    {
        WarningInFunction
            << name_ << ": density at the pressure inside the bubbles not "
            << "converged in laplaceMaxIter = " << laplaceMaxIter_
            << " iterations, evaluations = " << nUnconverged
            << ", max change = "
            << returnReduce(rhoChangeMax_, maxOp<scalar>()) << endl;
    }

    nRhoUnconverged_ = 0;
    rhoChangeMax_ = 0;
}


void Foam::dispersedPhase::correctNodeThermo()
{
    const fvMesh& mesh = this->mesh();
    const volScalarField& p = thermo_->p();
    const volScalarField& Tphase = thermo_->T();
    const labelList cells(identity(mesh.nCells()));

    // With the composition of the gas, every node on its own composition,
    // in the cells and on the faces of the patches. A node that carries
    // nothing has no composition: it takes the temperature of the phase
    // and the density of its equation of state at that temperature and p
    if (composition_)
    {
        scalarField Y;

        forAll(quadrature_.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature_.nodes()[nodei];
            const volScalarField& w = node.weight();
            const volScalarField& h = node.abscissae()[enthalpyIndex_];
            const volScalarField& size = node.abscissae()[sizeIndex_];

            volScalarField& T = Ts_[nodei];
            volScalarField& rho = rhos_[nodei];

            DynamicList<label> emptyCells;

            forAll(T, celli)
            {
                if (w[celli] > 0)
                {
                    nodeComposition(nodei, celli, -1, Y);

                    // An enthalpy outside those of the composition of the
                    // node at TMin and TMax, at p, stops the run with the
                    // state of the cell before the temperature is computed:
                    // outside its range the thermo extrapolates or fails
                    const scalar hMin = mixtureHs(Y, p[celli], TMin_);
                    const scalar hMax = mixtureHs(Y, p[celli], TMax_);

                    if (h[celli] < hMin || h[celli] > hMax)
                    {
                        nodeRangeError(nodei, celli, hMin, hMax, Y);
                    }

                    // The temperature at p, the enthalpies of the gases not
                    // depending on the pressure; the density at the pressure
                    // inside the bubbles with laplacePressure
                    T[celli] = mixtureT(Y, h[celli], p[celli], T[celli]);

                    rho[celli] =
                        nodeRho
                        (
                            size[celli],
                            p[celli],
                            rho[celli],
                            [&](const scalar pi)
                            {
                                return mixtureRho(Y, pi, T[celli]);
                            }
                        );
                }
                else
                {
                    T[celli] = Tphase[celli];
                    emptyCells.append(celli);
                }
            }

            if (emptyCells.size())
            {
                const scalarField rhoEmpty
                (
                    thermo_->rhoEoS
                    (
                        scalarField(p.primitiveField(), emptyCells),
                        scalarField(T.primitiveField(), emptyCells),
                        emptyCells
                    )
                );

                forAll(emptyCells, i)
                {
                    rho[emptyCells[i]] = rhoEmpty[i];
                }
            }

            forAll(T.boundaryField(), patchi)
            {
                const scalarField& wp = w.boundaryField()[patchi];
                const scalarField& pp = p.boundaryField()[patchi];
                const scalarField& hp = h.boundaryField()[patchi];
                const scalarField& sizep = size.boundaryField()[patchi];
                const scalarField& rhoLast = rho.boundaryField()[patchi];

                scalarField Tp(T.boundaryField()[patchi]);
                scalarField rhop(rhoLast);
                const labelUList& faceCells =
                    mesh.boundary()[patchi].faceCells();

                DynamicList<label> emptyFaces;

                forAll(Tp, facei)
                {
                    if (wp[facei] > 0)
                    {
                        nodeComposition(nodei, facei, patchi, Y);

                        Tp[facei] =
                            mixtureT(Y, hp[facei], pp[facei], Tp[facei]);

                        rhop[facei] =
                            nodeRho
                            (
                                sizep[facei],
                                pp[facei],
                                rhoLast[facei],
                                [&](const scalar pi)
                                {
                                    return mixtureRho(Y, pi, Tp[facei]);
                                }
                            );
                    }
                    else
                    {
                        Tp[facei] = Tphase.boundaryField()[patchi][facei];
                        emptyFaces.append(facei);
                    }
                }

                // The equation of state of the mixture of the cell next to
                // the face, at the pressure and the temperature of the face
                if (emptyFaces.size())
                {
                    const scalarField rhoEmpty
                    (
                        thermo_->rhoEoS
                        (
                            scalarField(pp, emptyFaces),
                            scalarField(Tp, emptyFaces),
                            labelList(faceCells, emptyFaces)
                        )
                    );

                    forAll(emptyFaces, i)
                    {
                        rhop[emptyFaces[i]] = rhoEmpty[i];
                    }
                }

                T.boundaryFieldRef()[patchi] = Tp;
                rho.boundaryFieldRef()[patchi] = rhop;
            }
        }

        warnNodeRho();

        return;
    }

    // The enthalpies of the gas of every cell at TMin and TMax, at p: an
    // enthalpy of a node outside them stops the run with the state of the
    // cell before the temperature is computed, since outside its range the
    // thermo extrapolates or fails
    const scalarField hMin
    (
        thermo_->he(p.primitiveField(), scalarField(cells.size(), TMin_), cells)
    );

    const scalarField hMax
    (
        thermo_->he(p.primitiveField(), scalarField(cells.size(), TMax_), cells)
    );

    forAll(quadrature_.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];
        const volScalarField& w = node.weight();
        const volScalarField& h = node.abscissae()[enthalpyIndex_];
        const volScalarField& size = node.abscissae()[sizeIndex_];

        volScalarField& T = Ts_[nodei];
        volScalarField& rho = rhos_[nodei];

        // The temperature of the enthalpy of the node where it carries
        // anything, at p, the enthalpies of the gases not depending on the
        // pressure; where it carries nothing its enthalpy is no one's and it
        // has the temperature of the phase. The density of the equation of
        // state at that temperature, at the pressure inside the bubbles
        // with laplacePressure, from that of the step before, and at p
        // where the node carries nothing
        {
            forAll(w, celli)
            {
                if
                (
                    w[celli] > 0
                 && (h[celli] < hMin[celli] || h[celli] > hMax[celli])
                )
                {
                    nodeRangeError
                    (
                        nodei,
                        celli,
                        hMin[celli],
                        hMax[celli],
                        scalarField()
                    );
                }
            }

            const scalarField Th
            (
                thermo_->THE
                (
                    h.primitiveField(),
                    p.primitiveField(),
                    T.primitiveField(),
                    cells
                )
            );

            scalarField& Ti = T.primitiveFieldRef();

            forAll(Ti, celli)
            {
                Ti[celli] = w[celli] > 0 ? Th[celli] : Tphase[celli];
            }

            nodeRhoEoS
            (
                w.primitiveField(),
                size.primitiveField(),
                p.primitiveField(),
                Ti,
                cells,
                rho.primitiveFieldRef()
            );
        }

        forAll(T.boundaryField(), patchi)
        {
            const scalarField& wp = w.boundaryField()[patchi];
            const scalarField& pp = p.boundaryField()[patchi];

            const scalarField Th
            (
                thermo_->THE
                (
                    h.boundaryField()[patchi],
                    pp,
                    T.boundaryField()[patchi],
                    patchi
                )
            );

            scalarField Tp(Tphase.boundaryField()[patchi]);

            forAll(Tp, facei)
            {
                if (wp[facei] > 0)
                {
                    Tp[facei] = Th[facei];
                }
            }

            T.boundaryFieldRef()[patchi] = Tp;

            // The equation of state of the mixture of the cell next to the
            // face, at the pressure and the temperature of the face
            scalarField rhop(rho.boundaryField()[patchi]);

            nodeRhoEoS
            (
                wp,
                size.boundaryField()[patchi],
                pp,
                Tp,
                mesh.boundary()[patchi].faceCells(),
                rhop
            );

            rho.boundaryFieldRef()[patchi] = rhop;
        }
    }

    warnNodeRho();
}


void Foam::dispersedPhase::correctPhaseThermo()
{
    const volScalarField& alpha = *this;

    // The thermo of the phase is a summary of its nodes: its enthalpy and
    // composition are their means over their mass, its density their mass
    // over their volume. On a patch the nodes are those of the boundary
    // moments as their conditions last set them (the fixed moments of a
    // sparger, the cell's under a zero gradient): the bubbles that cross the
    // face. The conditions of he, evaluated from the cells first, keep the
    // faces no bubbles cross and the constraint patches; by them alone a
    // sparger would keep the temperature of its file whatever it lets in.

    // The mass and the enthalpy of the bubbles per unit volume, cells and
    // boundary
    volScalarField mass
    (
        IOobject("mass", mesh().time().timeName(), mesh()),
        mesh(),
        dimensionedScalar(dimDensity, 0)
    );

    volScalarField enthalpy
    (
        IOobject("enthalpy", mesh().time().timeName(), mesh()),
        mesh(),
        dimensionedScalar(dimEnergy/dimVolume, 0)
    );

    forAll(quadrature_.nodes(), nodei)
    {
        const volScalarField nodeMass(alphas_[nodei]*rhos_[nodei]);

        mass += nodeMass;
        enthalpy += nodeMass*quadrature_.nodes()[nodei].abscissae()
            [enthalpyIndex_];
    }

    const volScalarField::Boundary& massBf = mass.boundaryField();
    const fvBoundaryMesh& patches = mesh().boundary();

    // The patches the nodes give the thermo on: not the constraint patches,
    // which their conditions evaluate
    auto fromNodes = [&](const label patchi)
    {
        return !polyPatch::constraintType(patches[patchi].patch().type());
    };

    // The composition of the phase where there are bubbles, the mean of the
    // nodes over their mass; where there are none it keeps the one it had
    if (composition_)
    {
        basicSpecieMixture& composition =
            refCast<rhoReactionThermo>(thermo_()).composition();

        forAll(composition.Y(), j)
        {
            volScalarField& Yj = composition.Y(j);

            volScalarField massY
            (
                IOobject("massY", mesh().time().timeName(), mesh()),
                mesh(),
                dimensionedScalar(dimDensity, 0)
            );

            forAll(quadrature_.nodes(), nodei)
            {
                massY +=
                    alphas_[nodei]*rhos_[nodei]
                   *quadrature_.nodes()[nodei].abscissae()[speciesIndex_ + j];
            }

            forAll(Yj, celli)
            {
                if (mass[celli] > 0)
                {
                    Yj[celli] = massY[celli]/mass[celli];
                }
            }

            Yj.correctBoundaryConditions();

            volScalarField::Boundary& YjBf = Yj.boundaryFieldRef();

            forAll(YjBf, patchi)
            {
                if (!fromNodes(patchi))
                {
                    continue;
                }

                const scalarField& massp = massBf[patchi];
                const scalarField& massYp = massY.boundaryField()[patchi];
                fvPatchScalarField& Yp = YjBf[patchi];

                forAll(Yp, facei)
                {
                    if (massp[facei] > 0)
                    {
                        Yp[facei] = massYp[facei]/massp[facei];
                    }
                }
            }
        }
    }

    // The enthalpy of the phase where there are bubbles, the mean of the
    // nodes over their mass; where there are none the phase keeps the one
    // it had, which no one carries
    volScalarField& he = thermo_->he();

    forAll(he, celli)
    {
        if (mass[celli] > 0)
        {
            he[celli] = enthalpy[celli]/mass[celli];
        }
    }

    he.correctBoundaryConditions();

    // Where T fixes its value the thermo takes the enthalpy from T, so T is
    // set there from the enthalpy of the nodes, and the correction of the
    // thermo gives he back as HE(THE(he)), within the tolerance of THE. A
    // fixedValue T keeps the value set, which is written and read on a
    // restart; a condition that sets its value at every evaluation
    // (inletOutlet, one that varies in time) takes its own value back on
    // the faces the bubbles leave
    volScalarField& T = thermo_->T();
    volScalarField::Boundary& heBf = he.boundaryFieldRef();
    volScalarField::Boundary& TBf = T.boundaryFieldRef();

    forAll(heBf, patchi)
    {
        if (!fromNodes(patchi))
        {
            continue;
        }

        const scalarField& massp = massBf[patchi];
        const scalarField& enthalpyp = enthalpy.boundaryField()[patchi];
        fvPatchScalarField& hep = heBf[patchi];

        forAll(hep, facei)
        {
            if (massp[facei] > 0)
            {
                hep[facei] = enthalpyp[facei]/massp[facei];
            }
        }

        fvPatchScalarField& Tp = TBf[patchi];

        if (Tp.fixesValue())
        {
            const scalarField Th
            (
                thermo_->THE
                (
                    hep,
                    thermo_->p().boundaryField()[patchi],
                    Tp,
                    patchi
                )
            );

            forAll(Tp, facei)
            {
                if (massp[facei] > 0)
                {
                    Tp[facei] = Th[facei];
                }
            }
        }
    }

    thermo_->correct();

    // The density of the phase, the mass of its nodes over their volume, on
    // the boundary from the nodes of the boundary moments, and on the
    // constraint patches by their conditions
    volScalarField& rho = thermo_->rho();

    forAll(rho, celli)
    {
        if (alpha[celli] > 0 && mass[celli] > 0)
        {
            rho[celli] = mass[celli]/alpha[celli];
        }
    }

    volScalarField::Boundary& rhoBf = rho.boundaryFieldRef();

    forAll(rhoBf, patchi)
    {
        if (!fromNodes(patchi))
        {
            continue;
        }

        const scalarField& massp = massBf[patchi];
        const scalarField& alphap = alpha.boundaryField()[patchi];
        fvPatchScalarField& rhop = rhoBf[patchi];

        forAll(rhop, facei)
        {
            if (alphap[facei] > 0 && massp[facei] > 0)
            {
                rhop[facei] = massp[facei]/alphap[facei];
            }
        }
    }

    rho.correctBoundaryConditions();
}


const Foam::basicSpecieMixture& Foam::dispersedPhase::composition() const
{
    if (!composition_)
    {
        FatalErrorInFunction
            << "The bubbles of phase " << name_ << " carry no composition: "
            << "their quadrature carries no scalars besides their size and "
            << "their enthalpy." << nl << exit(FatalError);
    }

    return *composition_;
}


const Foam::volScalarField& Foam::dispersedPhase::Y
(
    const label nodei,
    const label speciei
) const
{
    composition();

    return quadrature_.nodes()[nodei].abscissae()[speciesIndex_ + speciei];
}


const Foam::volScalarField& Foam::dispersedPhase::h(const label nodei) const
{
    if (!energy())
    {
        FatalErrorInFunction
            << "The bubbles of phase " << name_ << " carry no enthalpy: "
            << "their quadrature carries no scalar besides their size."
            << nl << exit(FatalError);
    }

    return quadrature_.nodes()[nodei].abscissae()[enthalpyIndex_];
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::resolvedWeight(const label nodei) const
{
    const volScalarField& alpha = *this;
    const dimensionedScalar small(dimless, VSMALL);

    tmp<volScalarField> tweight
    (
        volScalarField::New
        (
            IOobject::groupName("resolvedWeight", alphas_[nodei].group()),
            Foam::min
            (
                alphas_[nodei]/Foam::max(alpha*resolvedShare_, small),
                scalar(1)
            )
        )
    );

    // Where there are no bubbles, no velocity of the moments
    volScalarField& weight = tweight.ref();

    forAll(weight, celli)
    {
        if (alpha[celli] <= VSMALL)
        {
            weight[celli] = 0;
        }
    }

    return tweight;
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::mu(const label nodei) const
{
    if (nodeTransport_)
    {
        return tmp<volScalarField>::New(mus_[nodei]);
    }

    return thermo_->mu();
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::nu(const label nodei) const
{
    if (nodeTransport_)
    {
        return mus_[nodei]/rhos_[nodei];
    }

    return thermo_->nu();
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::kappa(const label nodei) const
{
    if (nodeTransport_)
    {
        return tmp<volScalarField>::New(kappas_[nodei]);
    }

    return thermo_->kappa();
}


void Foam::dispersedPhase::correctNodeTransport()
{
    if (!nodeTransport_)
    {
        return;
    }

    const fvMesh& mesh = this->mesh();

    volScalarField& T = thermo_->T();
    volScalarField& he = thermo_->he();

    // Every field the thermo sets, which it is given back with its old times
    volScalarField& rho = thermo_->rho();
    volScalarField& psi =
        mesh.lookupObjectRef<volScalarField>(thermo_->psi().name());
    volScalarField& muT =
        mesh.lookupObjectRef<volScalarField>(thermo_->mu()().name());
    volScalarField& alphaT =
        mesh.lookupObjectRef<volScalarField>(thermo_->alpha().name());

    const fieldLevels T0(saveLevels(T));
    const fieldLevels he0(saveLevels(he));
    const fieldLevels rho0(saveLevels(rho));
    const fieldLevels psi0(saveLevels(psi));
    const fieldLevels mu0(saveLevels(muT));
    const fieldLevels alpha0(saveLevels(alphaT));

    const label nSpecies = composition_ ? composition_->species().size() : 0;

    List<fieldLevels> Y0(nSpecies);

    forAll(Y0, j)
    {
        Y0[j] = saveLevels(composition_->Y(j));
    }

    basicSpecieMixture* composition =
        composition_
      ? &refCast<rhoReactionThermo>(thermo_()).composition()
      : nullptr;

    scalarField Y(nSpecies);

    // The patches the nodes give the phase its state on: not the constraint
    // patches, which their conditions evaluate
    const fvBoundaryMesh& patches = mesh.boundary();

    auto fromNodes = [&](const label patchi)
    {
        return !polyPatch::constraintType(patches[patchi].patch().type());
    };

    forAll(quadrature_.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];

        const scalarField& w = node.weight().primitiveField();
        const scalarField& hi =
            node.abscissae()[enthalpyIndex_].primitiveField();
        const scalarField& Ti = Ts_[nodei].primitiveField();

        // The thermo holds the state of the node in every cell where the
        // node carries anything, and that of the phase elsewhere
        forAll(w, celli)
        {
            if (w[celli] > 0)
            {
                if (composition)
                {
                    nodeComposition(nodei, celli, -1, Y);

                    forAll(Y, j)
                    {
                        composition->Y(j)[celli] = Y[j];
                    }
                }

                he[celli] = hi[celli];
                T[celli] = Ti[celli];
            }
            else
            {
                forAll(Y0, j)
                {
                    composition->Y(j)[celli] = Y0[j].internal[0][celli];
                }

                he[celli] = he0.internal[0][celli];
                T[celli] = T0.internal[0][celli];
            }
        }

        // And on every face of the patches the nodes give the phase its
        // state on where the node carries anything, the faces it does not
        // cross and the constraint patches keeping the phase's (restored
        // before every node)
        forAll(T.boundaryField(), patchi)
        {
            if (!fromNodes(patchi))
            {
                continue;
            }

            const scalarField& wp = node.weight().boundaryField()[patchi];
            const scalarField& hp =
                node.abscissae()[enthalpyIndex_].boundaryField()[patchi];
            const scalarField& Tp = Ts_[nodei].boundaryField()[patchi];

            fvPatchScalarField& hep = he.boundaryFieldRef()[patchi];
            fvPatchScalarField& Tphasep = T.boundaryFieldRef()[patchi];

            forAll(wp, facei)
            {
                if (wp[facei] > 0)
                {
                    if (composition)
                    {
                        nodeComposition(nodei, facei, patchi, Y);

                        forAll(Y, j)
                        {
                            composition->Y(j).boundaryFieldRef()[patchi][facei]
                                = Y[j];
                        }
                    }

                    hep[facei] = hp[facei];
                    Tphasep[facei] = Tp[facei];
                }
            }
        }

        thermo_->correct();

        mus_[nodei] == muT;
        kappas_[nodei] == thermo_->kappa();

        // The state of the phase before the next node
        restoreLevels(T, T0);
        restoreLevels(he, he0);

        forAll(Y0, j)
        {
            restoreLevels(composition->Y(j), Y0[j]);
        }
    }

    // The thermo of the phase as it was

    restoreLevels(T, T0);
    restoreLevels(he, he0);
    restoreLevels(rho, rho0);
    restoreLevels(psi, psi0);
    restoreLevels(muT, mu0);
    restoreLevels(alphaT, alpha0);
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::Cp(const label nodei) const
{
    if (!energy())
    {
        return thermo_->Cp();
    }

    const fvMesh& mesh = this->mesh();
    const volScalarField& p = thermo_->p();
    const volScalarField& T = Ts_[nodei];

    tmp<volScalarField> tCp
    (
        volScalarField::New
        (
            IOobject::groupName("Cp", T.group()),
            mesh,
            dimensionedScalar(dimSpecificHeatCapacity, 0)
        )
    );

    volScalarField& Cpi = tCp.ref();

    if (composition_)
    {
        scalarField Y;

        forAll(Cpi, celli)
        {
            nodeComposition(nodei, celli, -1, Y);
            Cpi[celli] = mixtureCp(Y, p[celli], T[celli]);
        }

        forAll(Cpi.boundaryField(), patchi)
        {
            scalarField& Cpp = Cpi.boundaryFieldRef()[patchi];

            forAll(Cpp, facei)
            {
                nodeComposition(nodei, facei, patchi, Y);

                Cpp[facei] =
                    mixtureCp
                    (
                        Y,
                        p.boundaryField()[patchi][facei],
                        T.boundaryField()[patchi][facei]
                    );
            }
        }

        return tCp;
    }

    Cpi.primitiveFieldRef() =
        thermo_->Cp
        (
            p.primitiveField(),
            T.primitiveField(),
            identity(mesh.nCells())
        );

    forAll(Cpi.boundaryField(), patchi)
    {
        Cpi.boundaryFieldRef()[patchi] =
            thermo_->Cp
            (
                p.boundaryField()[patchi],
                T.boundaryField()[patchi],
                patchi
            );
    }

    return tCp;
}


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::autoPtr<Foam::rhoThermo> Foam::dispersedPhase::newThermo
(
    const fvMesh& mesh,
    const word& phaseName
)
{
    // The dictionary of the quadrature says whether the bubbles carry their
    // composition, more than one scalar besides the size; it is read here
    // because the quadrature is built after the thermo, whose density the
    // nodes of a mass coordinate find
    const IOdictionary quadratureDict
    (
        IOobject
        (
            IOobject::groupName("quadratureProperties", phaseName),
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    label nScalars = 0;

    if (quadratureDict.found("basicMultivariateMomentInversion"))
    {
        nScalars =
            quadratureDict.subDict("basicMultivariateMomentInversion")
           .getOrDefault<label>("nScalars", 0);
    }

    if (nScalars > 1)
    {
        return autoPtr<rhoThermo>(rhoReactionThermo::New(mesh, phaseName).ptr());
    }

    return rhoThermo::New(mesh, phaseName);
}


Foam::PDFTransportModels::velocityPDFTransportModel&
Foam::dispersedPhase::transportOf(populationBalanceModel& populationBalance)
{
    auto* transport =
        dynamic_cast<PDFTransportModels::velocityPDFTransportModel*>
        (
            &populationBalance
        );

    if (!transport)
    {
        FatalErrorInFunction
            << "The population balance " << populationBalance.type()
            << " is not the transport of the moments of a velocity "
            << "distribution: the bubbles need the sizeVelocity model."
            << nl << exit(FatalError);
    }

    return *transport;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dispersedPhase::dispersedPhase
(
    const fvMesh& mesh,
    const dictionary& phaseProperties,
    const word& phaseName
)
:
    volScalarField
    (
        IOobject
        (
            IOobject::groupName("alpha", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("alpha", dimless, 0)
    ),
    name_(phaseName),
    dict_(phaseProperties.subDict(phaseName)),
    residualAlpha_("residualAlpha", dimless, dict_),
    minD_("minD", dimLength, dict_),
    maxD_("maxD", dimLength, dict_),
    Sc_(dict_.subOrEmptyDict("Sc")),
    nodeTransport_(dict_.getOrDefault<bool>("nodeTransport", false)),
    mus_(),
    kappas_(),
    resolvedShare_(dict_.getOrDefault<scalar>("resolvedShare", 1e-2)),
    laplacePressure_(dict_.getOrDefault<bool>("laplacePressure", false)),
    sigma_(0),
    laplaceMaxIter_(dict_.getOrDefault<label>("laplaceMaxIter", 20)),
    laplaceTolerance_(dict_.getOrDefault<scalar>("laplaceTolerance", 1e-12)),
    nRhoUnconverged_(0),
    rhoChangeMax_(0),
    TMin_(dict_.getOrDefault<scalar>("TMin", 100)),
    TMax_(dict_.getOrDefault<scalar>("TMax", 5000)),
    thermo_(newThermo(mesh, phaseName)),
    U_
    (
        IOobject
        (
            IOobject::groupName("U", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector("U", dimVelocity, Zero)
    ),
    phi_
    (
        IOobject
        (
            IOobject::groupName("phi", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("phi", dimVolume/dimTime, 0)
    ),
    alphaPhi_
    (
        IOobject
        (
            IOobject::groupName("alphaPhi", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("alphaPhi", dimVolume/dimTime, 0)
    ),
    alphaRhoPhi_
    (
        IOobject
        (
            IOobject::groupName("alphaRhoPhi", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("alphaRhoPhi", dimMass/dimTime, 0)
    ),
    pbeDict_
    (
        IOobject
        (
            "populationBalanceProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    populationBalance_
    (
        populationBalanceModel::New(phaseName, pbeDict_, phi_)
    ),
    transport_(transportOf(populationBalance_())),
    quadrature_
    (
        mesh.lookupObjectRef<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", phaseName)
        )
    ),
    sizeIndex_(quadrature_.nodes()[0].sizeIndex()),
    sizeMeasure_
    (
        sizeIndex_ == -1 ? sizeMeasure::mass : calcSizeMeasure()
    ),
    enthalpyIndex_(sizeIndex_ == -1 ? -1 : calcEnthalpyIndex()),
    Us_(quadrature_.nodes().size()),
    startRanking_(),
    startRankingAcross_(),
    startRankingAny_(false),
    startSizes_(),
    nodesAhead_(false),
    alphas_(quadrature_.nodes().size()),
    ds_(quadrature_.nodes().size()),
    Ts_(),
    rhos_(),
    speciesIndex_(-1),
    composition_(nullptr),
    chemistry_(),
    massShares_(),
    massSolubilities_(),
    massSpecies_(),
    d_
    (
        IOobject
        (
            IOobject::groupName("d", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("d", dimLength, 0)
    ),
    maxDWarned_(false),
    maxDReportIndex_(-1)
{
    thermo_->validate("dispersedPhase " + name_, "h", "e");

    if (resolvedShare_ <= 0 || resolvedShare_ > 1)
    {
        FatalIOErrorInFunction(dict_)
            << "The share of the bubbles of its cell below which the velocity "
            << "of a node of phase " << name_ << " is not the one of its "
            << "moments is in (0, 1], not " << resolvedShare_ << "." << nl
            << exit(FatalIOError);
    }

    if (minD_.value() <= 0 || minD_.value() > maxD_.value())
    {
        FatalIOErrorInFunction(dict_)
            << "The diameters of the nodes of phase " << name_ << " are "
            << "kept within [minD, maxD] = [" << minD_.value() << ", "
            << maxD_.value() << "], which must be positive and ordered."
            << nl << exit(FatalIOError);
    }

    if (TMin_ <= 0 || TMin_ >= TMax_)
    {
        FatalIOErrorInFunction(dict_)
            << "The temperature range of the gas of phase " << name_
            << ", [TMin, TMax] = [" << TMin_ << ", " << TMax_ << "] K, must "
            << "be positive and ordered." << nl << exit(FatalIOError);
    }

    if (sizeIndex_ == -1)
    {
        FatalErrorInFunction
            << "The quadrature of phase " << name_ << " has no size: none "
            << "of its coordinates has the dimensions of a mass, a volume "
            << "or a length." << nl
            << exit(FatalError);
    }

    // The transport conserves the moments, among which the mass of the gas
    // only where the size is the mass of a bubble: on a volume or a length
    // the volume of a bubble does not follow the pressure, and the mass of a
    // gas whose density does is not conserved
    if (sizeMeasure_ != sizeMeasure::mass && !thermo_->incompressible())
    {
        FatalErrorInFunction
            << "The size of the bubbles of phase " << name_ << " is a "
            << (sizeMeasure_ == sizeMeasure::volume ? "volume" : "length")
            << ", and their gas is compressible: its mass is conserved only "
            << "where the size is the mass of a bubble." << nl
            << "    Give the size the dimensions of a mass, " << dimMass
            << ", or the gas an equation of state whose density does not "
            << "depend on the pressure, in constant/thermophysicalProperties."
            << name_ << "." << nl
            << exit(FatalError);
    }

    forAll(alphas_, nodei)
    {
        const word node(IOobject::groupName(name_, Foam::name(nodei)));

        // The velocity of the momentum equation of the node, read on a
        // restart: the moments rebuilt from it before their sources do not
        // give it back. Without a file it is a copy of the velocity
        // abscissa, with its patch types, those of U.<phase>, and the patch
        // values of the inverted boundary moments before it is evaluated. The
        // abscissae stay those of the moments read; the nodes take these
        // velocities at the start of the step (startVelocities)
        IOobject UIO
        (
            IOobject::groupName("U", node),
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        );

        if (UIO.typeHeaderOk<volVectorField>(true))
        {
            Us_.set(nodei, new volVectorField(UIO, mesh));
        }
        else
        {
            Us_.set
            (
                nodei,
                new volVectorField
                (
                    IOobject
                    (
                        UIO.name(),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    quadrature_.nodes()[nodei].velocityAbscissae()
                )
            );
        }

        alphas_.set
        (
            nodei,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName("alpha", node),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("alpha", dimless, 0)
            )
        );

        ds_.set
        (
            nodei,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName("d", node),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("d", dimLength, 0)
            )
        );
    }

    if (energy())
    {
        if (sizeMeasure_ != sizeMeasure::mass)
        {
            FatalErrorInFunction
                << "The bubbles of phase " << name_ << " carry their "
                << "enthalpy, so the volume of a bubble follows its "
                << "temperature: their size has to be their mass." << nl
                << exit(FatalError);
        }

        if (thermo_->he().member() != "h")
        {
            FatalErrorInFunction
                << "The bubbles of phase " << name_ << " carry their "
                << "sensible enthalpy, and the thermo of the phase carries "
                << thermo_->he().name() << "." << nl
                << "    Set energy sensibleEnthalpy in "
                << "constant/thermophysicalProperties." << name_ << "." << nl
                << exit(FatalError);
        }

        // The composition of the gas, the scalars after the enthalpy
        const label nScalars = quadrature_.nodes()[0].scalarIndexes().size();

        if (nScalars > 2)
        {
            if (!isA<rhoReactionThermo>(thermo_()))
            {
                FatalErrorInFunction
                    << "The bubbles of phase " << name_ << " carry their "
                    << "composition, and the thermo of the phase has no "
                    << "species." << nl << exit(FatalError);
            }

            composition_ =
                &refCast<rhoReactionThermo>(thermo_()).composition();

            speciesIndex_ = enthalpyIndex_ + 1;

            // The chemistry of the gas, where the case has it
            IOobject chemistryIO
            (
                IOobject::groupName("chemistryProperties", name_),
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            );

            if (chemistryIO.typeHeaderOk<IOdictionary>(true))
            {
                chemistry_.reset
                (
                    basicChemistryModel::New
                    <
                        BasicChemistryModel<rhoReactionThermo>
                    >
                    (
                        refCast<rhoReactionThermo>(thermo_())
                    ).ptr()
                );
            }

            const label nSpecies = composition_->species().size();

            if (nScalars - 2 != nSpecies)
            {
                FatalErrorInFunction
                    << "The bubbles of phase " << name_ << " carry "
                    << nScalars - 2 << " mass fractions, and the thermo of "
                    << "the phase has " << nSpecies << " species, "
                    << composition_->species() << "." << nl
                    << "    Set nScalars to " << nSpecies + 1 << " in "
                    << "constant/quadratureProperties." << name_ << "." << nl
                    << exit(FatalError);
            }

            for (label j = 0; j < nSpecies; j++)
            {
                const dimensionSet& dims =
                    quadrature_.nodes()[0].abscissae()[speciesIndex_ + j]
                   .dimensions();

                if (dims != dimless)
                {
                    FatalErrorInFunction
                        << "The mass fraction of species "
                        << composition_->species()[j] << " of the bubbles "
                        << "of phase " << name_ << " has dimensions " << dims
                        << "." << nl << exit(FatalError);
                }
            }
        }

        Ts_.setSize(nNodes());
        rhos_.setSize(nNodes());

        forAll(Ts_, nodei)
        {
            const word node(IOobject::groupName(name_, Foam::name(nodei)));

            Ts_.set
            (
                nodei,
                new volScalarField
                (
                    IOobject
                    (
                        IOobject::groupName("T", node),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    thermo_->T(),
                    calculatedFvPatchScalarField::typeName
                )
            );

            rhos_.set
            (
                nodei,
                new volScalarField
                (
                    IOobject
                    (
                        IOobject::groupName("rho", node),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    thermo_->rho(),
                    calculatedFvPatchScalarField::typeName
                )
            );

            // The diameter and the number density the kernels of the
            // population balance take of a node are those of its density
            quadrature_.nodes()[nodei].setDensity(rhos_[nodei]);
        }

        if (nodeTransport_)
        {
            mus_.setSize(nNodes());
            kappas_.setSize(nNodes());

            forAll(mus_, nodei)
            {
                const word node(IOobject::groupName(name_, Foam::name(nodei)));

                mus_.set
                (
                    nodei,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName("mu", node),
                            mesh.time().timeName(),
                            mesh
                        ),
                        thermo_->mu()
                    )
                );

                kappas_.set
                (
                    nodei,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName("kappa", node),
                            mesh.time().timeName(),
                            mesh
                        ),
                        thermo_->kappa()
                    )
                );
            }
        }
    }
    else if (nodeTransport_)
    {
        FatalIOErrorInFunction(dict_)
            << "The nodes of phase " << name_ << " have no temperature of "
            << "their own, nor a composition, without their enthalpy: "
            << "nodeTransport needs a quadrature that carries it." << nl
            << exit(FatalIOError);
    }

    // The gas of every node at the pressure inside its bubbles, p + 4
    // sigma/d: the nodes need densities of their own, those of their
    // enthalpies, and the surface tension of the pair of the bubbles and
    // the other phase of the list of phases, from the sigma list
    if (laplacePressure_)
    {
        if (!energy())
        {
            FatalIOErrorInFunction(dict_)
                << "The nodes of phase " << name_ << " have no density of "
                << "their own without their enthalpy, so none at the "
                << "pressure inside their bubbles: laplacePressure needs a "
                << "quadrature that carries it." << nl
                << exit(FatalIOError);
        }

        const wordList phases(phaseProperties.get<wordList>("phases"));
        word other;

        forAll(phases, phasei)
        {
            if (phases[phasei] != name_)
            {
                other = phases[phasei];
                break;
            }
        }

        if (other.empty())
        {
            FatalIOErrorInFunction(phaseProperties)
                << "The surface tension of the bubbles of phase " << name_
                << " needs the other phase of the list of phases, which has "
                << "none besides it: " << phases << nl
                << exit(FatalIOError);
        }

        sigma_ =
            interfacialTransfer::pairInfo(phaseProperties, name_, "in", other)
           .sigma().value();

        if (sigma_ <= 0)
        {
            FatalIOErrorInFunction(phaseProperties)
                << "The Laplace pressure inside the bubbles of phase " << name_
                << " needs a positive surface tension of (" << name_ << " and "
                << other << "), not " << sigma_ << " N/m." << nl
                << exit(FatalIOError);
        }

        Info<< name_ << ": laplacePressure = yes, sigma = " << sigma_
            << " N/m" << nl << endl;
    }

    correct();

    correctNodeTransport();

    // The volume fraction and the density of the phase keep their values
    // at the start of every step, the first included, for the rates of
    // change a pressure equation takes, and so do the moments, which every
    // transport of the step starts from
    this->oldTime();
    thermo_->rho().oldTime();

    forAll(quadrature_.moments(), mi)
    {
        quadrature_.moments()[mi].oldTime();
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dispersedPhase::~dispersedPhase()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::nodeBubbleVolume(const label nodei) const
{
    return
        bubbleVolume
        (
            quadrature_.nodes()[nodei].abscissae()[sizeIndex_],
            rho(nodei)
        );
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::fluxBubbleVolume(const label nodei) const
{
    // The face weights the scheme keeps are those of the nodes of the
    // start of the step (prepareFluxes), and the volume their fluxes carry
    // is that of the mass of a bubble of the same nodes at its density now;
    // before the first prepareFluxes, the nodes as they are
    if (!startSizes_.set(nodei))
    {
        return nodeBubbleVolume(nodei);
    }

    return bubbleVolume(startSizes_[nodei], rho(nodei));
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::nodeAlpha(const label nodei) const
{
    return
        Foam::max
        (
            quadrature_.nodes()[nodei].weight(),
            dimensionedScalar(inv(dimVolume), 0)
        )
       *nodeBubbleVolume(nodei);
}


void Foam::dispersedPhase::updateFluxesFromNodes()
{
    const velocityMomentAdvection& advection = transport_.momentAdvection();

    alphaPhi_ = dimensionedScalar("alphaPhi", dimVolume/dimTime, 0);
    alphaRhoPhi_ = dimensionedScalar("alphaRhoPhi", dimMass/dimTime, 0);

    forAll(quadrature_.nodes(), nodei)
    {
        // The volume and the mass of one bubble of the node
        const volScalarField V(fluxBubbleVolume(nodei));

        alphaPhi_ += advection.flux(nodei, V);
        alphaRhoPhi_ += advection.flux(nodei, V*rho(nodei));
    }
}


void Foam::dispersedPhase::solve()
{
    // The nodes of the start of the step, and the flux of every node that
    // of its velocity interpolated with the share of its presence on the
    // two sides of the faces (presenceShare)
    prepareFluxes(Us_, true);

    PtrList<surfaceScalarField> phis(Us_.size());

    forAll(phis, nodei)
    {
        phis.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject::groupName
                (
                    "phi",
                    IOobject::groupName(name(), Foam::name(nodei))
                ),
                surfaceInterpolationScheme<vector>::interpolate
                (
                    Us_[nodei],
                    presenceShare(nodei)
                )
              & mesh().Sf()
            )
        );

        phis[nodei].setOriented(true);
    }

    setNodeFaceFluxes(phis);
    advect();
    correctMoments();
    integrateSources();
}


Foam::labelListList Foam::dispersedPhase::nodesAtStart()
{
    checkMomentsCurrent("the inversion of the start of the step");

    const label nNodes = quadrature_.nodes().size();

    // The nodes as they are, which the velocities given belong to
    List<scalarField> wBefore(nNodes);
    List<scalarField> mBefore(nNodes);

    if (sizeIndex_ != -1)
    {
        forAll(quadrature_.nodes(), nodei)
        {
            const auto& node = quadrature_.nodes()[nodei];

            wBefore[nodei] = node.weight().primitiveField();
            mBefore[nodei] = node.abscissae()[sizeIndex_].primitiveField();
        }
    }

    // The moments as they were at the start of the step, and their nodes
    forAll(quadrature_.moments(), mi)
    {
        volVelocityMoment& m = quadrature_.moments()[mi];
        m == m.oldTime();
    }

    quadrature_.updateQuadrature();

    labelListList from;

    if (sizeIndex_ == -1)
    {
        return from;
    }

    // Every node of weight takes the velocity of the node nearest to it in
    // size, |ln(m/m_j)|, among those of weight the velocities belong to;
    // the map holds the cells where some node takes that of another
    labelList fromCell(nNodes);

    forAll(mesh().C(), celli)
    {
        bool permuted = false;

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            const auto& node = quadrature_.nodes()[nodei];

            fromCell[nodei] = nodei;

            if (node.weight()[celli] <= 0)
            {
                continue;
            }

            const scalar m = node.abscissae()[sizeIndex_][celli];

            scalar best = GREAT;

            for (label nodej = 0; nodej < nNodes; nodej++)
            {
                if (wBefore[nodej][celli] <= 0 || mBefore[nodej][celli] <= 0)
                {
                    continue;
                }

                const scalar distance =
                    mag
                    (
                        Foam::log(Foam::max(m, VSMALL)/mBefore[nodej][celli])
                    );

                // Another node replaces the nearest so far only where it
                // is nearer by more than a relative SMALL, and the node
                // itself wherever it is as near: a tie is not a permutation
                if
                (
                    nodej == nodei
                  ? distance*(1 - SMALL) <= best
                  : distance < best*(1 - SMALL)
                )
                {
                    best = distance;
                    fromCell[nodei] = nodej;
                }
            }

            permuted = permuted || fromCell[nodei] != nodei;
        }

        if (permuted)
        {
            from.setSize(mesh().nCells());
            from[celli] = fromCell;
        }
    }

    return from;
}


void Foam::dispersedPhase::matchVelocities
(
    const labelListList& from,
    PtrList<volVectorField>& Us
) const
{
    const label nNodes = Us.size();
    List<vector> UCell(nNodes);

    forAll(from, celli)
    {
        if (from[celli].empty())
        {
            continue;
        }

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            UCell[nodei] = Us[nodei][celli];
        }

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            Us[nodei][celli] = UCell[from[celli][nodei]];
        }
    }
}


void Foam::dispersedPhase::matchFaceHistories
(
    PtrList<surfaceScalarField>& phis,
    const bool ownerSide
) const
{
    if (!startRankingAny_)
    {
        return;
    }

    const fvMesh& mesh = this->mesh();
    const label nNodes = phis.size();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    List<scalar> phiFace(nNodes);

    // A history of a side of a face is the flux of the nodes of the cell of
    // that side, and follows them: on an internal face the owner or the
    // neighbour, each by its own map
    if (!startRanking_.empty())
    {
        forAll(nei, facei)
        {
            const labelList& from =
                startRanking_[ownerSide ? own[facei] : nei[facei]];

            if (from.empty())
            {
                continue;
            }

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                phiFace[nodei] = phis[nodei][facei];
            }

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                phis[nodei][facei] = phiFace[from[nodei]];
            }
        }
    }

    // On a boundary face the cell of the face, but for the neighbour's side
    // on a coupled patch, the stream of the cell across, which follows the
    // map of that cell: the two sides of the patch then hold one history
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        // An empty patch holds no values
        if (phis[0].boundaryField()[patchi].empty())
        {
            continue;
        }

        const bool across = !ownerSide && patch.coupled();
        const labelUList& faceCells = patch.faceCells();
        const label bStart = patch.start() - mesh.nInternalFaces();

        forAll(faceCells, pfacei)
        {
            if (!across)
            {
                if
                (
                    startRanking_.empty()
                 || startRanking_[faceCells[pfacei]].empty()
                )
                {
                    continue;
                }
            }

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                phiFace[nodei] = phis[nodei].boundaryField()[patchi][pfacei];
            }

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                const label fromi =
                    across
                  ? startRankingAcross_[nodei][bStart + pfacei]
                  : startRanking_[faceCells[pfacei]][nodei];

                phis[nodei].boundaryFieldRef()[patchi][pfacei] =
                    phiFace[fromi];
            }
        }
    }
}


void Foam::dispersedPhase::matchNodeFields
(
    PtrList<volScalarField>& fields
) const
{
    if (startRanking_.empty() || fields.empty())
    {
        return;
    }

    const label nNodes = fields.size();
    List<scalar> valueCell(nNodes);

    forAll(startRanking_, celli)
    {
        const labelList& from = startRanking_[celli];

        if (from.empty())
        {
            continue;
        }

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            valueCell[nodei] = fields[nodei][celli];
        }

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            fields[nodei][celli] = valueCell[from[nodei]];
        }
    }
}


Foam::PtrList<Foam::volVectorField> Foam::dispersedPhase::startVelocities
(
    const PtrList<volVectorField>& Us,
    const bool match
)
{
    const labelListList from(nodesAtStart());

    if (match)
    {
        startRanking_ = from;

        // The maps of the cells across the coupled patches, which the
        // histories of the neighbour's side of their faces follow: on every
        // boundary face the map of its cell, the identity where it has
        // none, swapped over the coupled patches
        startRankingAny_ = returnReduce(!from.empty(), orOp<bool>());

        if (startRankingAny_)
        {
            const fvMesh& mesh = this->mesh();
            const label nNodes = Us.size();

            startRankingAcross_.setSize(nNodes);

            forAll(startRankingAcross_, nodei)
            {
                labelList& fromAcross = startRankingAcross_[nodei];

                fromAcross.setSize(mesh.nBoundaryFaces());
                fromAcross = nodei;

                if (!from.empty())
                {
                    forAll(mesh.boundary(), patchi)
                    {
                        const fvPatch& patch = mesh.boundary()[patchi];
                        const labelUList& faceCells = patch.faceCells();
                        const label bStart =
                            patch.start() - mesh.nInternalFaces();

                        forAll(faceCells, pfacei)
                        {
                            const labelList& fromCell =
                                from[faceCells[pfacei]];

                            if (!fromCell.empty())
                            {
                                fromAcross[bStart + pfacei] = fromCell[nodei];
                            }
                        }
                    }
                }

                syncTools::swapBoundaryFaceList(mesh, fromAcross);
            }
        }
    }

    // The velocities given, each on the node of the start of the step it
    // belongs to
    PtrList<volVectorField> UsMatched(Us.size());

    forAll(Us, nodei)
    {
        UsMatched.set(nodei, new volVectorField(Us[nodei]));
    }

    if (from.size())
    {
        matchVelocities(from, UsMatched);
    }

    if (match)
    {
        forAll(Us_, nodei)
        {
            Us_[nodei] == UsMatched[nodei];
        }
    }

    forAll(quadrature_.nodes(), nodei)
    {
        quadrature_.nodes()[nodei].velocityAbscissae() = Us_[nodei];
    }

    return UsMatched;
}


Foam::scalar Foam::dispersedPhase::velocityCoNum() const
{
    const fvMesh& mesh = this->mesh();
    const scalar deltaT = mesh.time().deltaTValue();

    scalar CoNum = 0;

    forAll(Us_, nodei)
    {
        // The boundary values evaluated: without a file the velocity is a
        // copy of the velocity abscissa, whose patch values are those of the
        // inverted boundary moments, a wall-normal velocity on a wall
        // included
        volVectorField U(Us_[nodei]);
        U.correctBoundaryConditions();

        const scalarField sumPhi
        (
            fvc::surfaceSum(mag(fvc::flux(U)))().primitiveField()
        );

        CoNum =
            Foam::max(CoNum, 0.5*gMax(sumPhi/mesh.V().field())*deltaT);
    }

    return CoNum;
}


Foam::scalar Foam::dispersedPhase::realizableDeltaTFactor() const
{
    return transport_.momentAdvection().realizableDeltaTFactor();
}


Foam::tmp<Foam::surfaceScalarField>
Foam::dispersedPhase::presenceShare(const label nodei) const
{
    return transport_.momentAdvection().presenceShare(nodei);
}


Foam::tmp<Foam::surfaceScalarField> Foam::dispersedPhase::faceFraction
(
    const label nodei,
    const surfaceScalarField& direction
) const
{
    PtrList<volScalarField> nodeVolumes(quadrature_.nodes().size());

    forAll(nodeVolumes, nodej)
    {
        nodeVolumes.set(nodej, fluxBubbleVolume(nodej));
    }

    return
        transport_.momentAdvection().faceValue(nodei, nodeVolumes, direction);
}


void Foam::dispersedPhase::setNodeFaceFluxes
(
    const PtrList<surfaceScalarField>& phis
)
{
    transport_.momentAdvection().setNodeFaceFluxes(phis);

    updateFluxesFromNodes();
}


void Foam::dispersedPhase::setNodeFaceFluxes
(
    const PtrList<surfaceScalarField>& phiOwns,
    const PtrList<surfaceScalarField>& phiNeis
)
{
    transport_.momentAdvection().setNodeFaceFluxes(phiOwns, phiNeis);

    updateFluxesFromNodes();
}


void Foam::dispersedPhase::sideFluxes
(
    const label nodei,
    const volVectorField& U,
    surfaceScalarField& phiOwn,
    surfaceScalarField& phiNei
) const
{
    transport_.momentAdvection().sideFluxes(nodei, U, phiOwn, phiNei);
}


void Foam::dispersedPhase::countedFractions
(
    const label nodei,
    surfaceScalarField& own,
    surfaceScalarField& nei
) const
{
    PtrList<volScalarField> nodeVolumes(quadrature_.nodes().size());

    forAll(nodeVolumes, nodej)
    {
        nodeVolumes.set(nodej, fluxBubbleVolume(nodej));
    }

    transport_.momentAdvection().countedFractions(nodei, nodeVolumes, own, nei);
}


Foam::PtrList<Foam::volVectorField> Foam::dispersedPhase::prepareFluxes
(
    const PtrList<volVectorField>& Us,
    const bool match
)
{
    PtrList<volVectorField> UsMatched(startVelocities(Us, match));

    transport_.momentAdvection().prepareNodeFluxes();

    // The sizes of the nodes of the start of the step, kept with the face
    // weights the scheme keeps from them: every volume given to the scheme
    // until the next call is that of these nodes (fluxBubbleVolume),
    // whatever the quadrature holds when it is asked for
    if (sizeIndex_ != -1)
    {
        startSizes_.setSize(quadrature_.nodes().size());

        forAll(startSizes_, nodei)
        {
            startSizes_.set
            (
                nodei,
                new volScalarField
                (
                    IOobject
                    (
                        IOobject::groupName
                        (
                            "startSize",
                            IOobject::groupName(name(), Foam::name(nodei))
                        ),
                        mesh().time().timeName(),
                        mesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    quadrature_.nodes()[nodei].abscissae()[sizeIndex_]
                )
            );
        }
    }

    return UsMatched;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::dispersedPhase::nodeFlux(const label nodei) const
{
    return
        transport_.momentAdvection().flux(nodei, fluxBubbleVolume(nodei));
}


void Foam::dispersedPhase::limitFluxes()
{
    PtrList<volScalarField> nodeVolumes(quadrature_.nodes().size());

    forAll(nodeVolumes, nodei)
    {
        nodeVolumes.set(nodei, fluxBubbleVolume(nodei));
    }

    const volScalarField& alpha = *this;

    transport_.momentAdvection().limitNodeFluxes
    (
        nodeVolumes,
        alpha.oldTime()
    );

    updateFluxesFromNodes();
}


const Foam::surfaceScalarField& Foam::dispersedPhase::relinquishedFlux() const
{
    return transport_.momentAdvection().relinquishedFlux();
}


Foam::label Foam::dispersedPhase::fluxesLimited() const
{
    return transport_.momentAdvection().fluxesLimited();
}


Foam::label Foam::dispersedPhase::scalarsBounded() const
{
    return transport_.momentAdvection().scalarsBounded();
}


const Foam::surfaceScalarField&
Foam::dispersedPhase::phiOwn(const label nodei) const
{
    return transport_.momentAdvection().phiOwn(nodei);
}


const Foam::surfaceScalarField&
Foam::dispersedPhase::phiNei(const label nodei) const
{
    return transport_.momentAdvection().phiNei(nodei);
}


bool Foam::dispersedPhase::correctable(const label patchi) const
{
    return transport_.momentAdvection().correctable(patchi);
}


bool Foam::dispersedPhase::admitsInflow(const label patchi) const
{
    return
        !mesh().boundary()[patchi].coupled()
     && transport_.momentAdvection().correctable(patchi)
     && transport_.momentAdvection().admitsInflow(patchi);
}


void Foam::dispersedPhase::advect()
{
    checkMomentsCurrent("the transport");

    populationBalance_->advect();

    correct();
}


void Foam::dispersedPhase::integrateSources()
{
    populationBalance_->integrateSources();

    // The sources act on the moments the velocities of the momentum
    // equations built (correctMoments): the nodes they leave, with their
    // velocities, are the state of the phase
    forAll(quadrature_.nodes(), nodei)
    {
        Us_[nodei] = quadrature_.nodes()[nodei].velocityAbscissae();
    }

    correct();
}


void Foam::dispersedPhase::correctMoments()
{
    forAll(quadrature_.nodes(), nodei)
    {
        quadrature_.nodes()[nodei].velocityAbscissae() = Us_[nodei];
    }

    quadrature_.updateMoments();
    nodesAhead_ = false;

    correct();
}


void Foam::dispersedPhase::flattenVelocities(const volScalarField& share)
{
    checkMomentsCurrent("the flattening of the velocities");

    // Where the gas is the phase itself its velocity conditioned on the
    // size is flat, a continuous gas having one velocity at a point: every
    // velocity moment <m^k u> is <m^k> <m u>/<m>, with the mean velocity of
    // the mass, which conserves the momentum of the bubbles that join the
    // gas. The moments are relaxed by the share s,
    //     <m^k u> = (1 - s) <m^k u> + s <m^k> <m u>/<m>,
    // and inverted. The size moments stay: the gas keeps its mass and the
    // sizes it has again when it is entrained.
    const volVelocityNode& node0 = quadrature_.nodes()[0];
    const labelList& scalarIndexes = node0.scalarIndexes();
    const labelList& velocityIndexes = node0.velocityIndexes();
    const labelListList& orders = quadrature_.momentOrders();
    const label nDims = orders[0].size();
    const label sizeCmpt = scalarIndexes[sizeIndex_];

    // The mass, <m>
    labelList massOrder(nDims, 0);
    massOrder[sizeCmpt] = 1;
    const volScalarField& m1 = quadrature_.moments()(massOrder);

    // Whether any cell has the share
    if (gMax(share.primitiveField()) <= 0)
    {
        return;
    }

    bool changed = false;

    forAll(orders, mi)
    {
        const labelList& order = orders[mi];

        // A velocity moment of first order in one component, of the size
        // alone among the scalars
        label velocityOrder = 0;
        label cmpt = -1;

        forAll(velocityIndexes, c)
        {
            velocityOrder += order[velocityIndexes[c]];

            if (order[velocityIndexes[c]] > 0)
            {
                cmpt = c;
            }
        }

        if (velocityOrder != 1)
        {
            continue;
        }

        bool sizeAlone = true;

        forAll(scalarIndexes, si)
        {
            if (si != sizeIndex_ && order[scalarIndexes[si]] > 0)
            {
                sizeAlone = false;
            }
        }

        if (!sizeAlone)
        {
            continue;
        }

        // <m^k> of the same k, and <m u_cmpt>
        labelList sizeOrder(nDims, 0);
        sizeOrder[sizeCmpt] = order[sizeCmpt];

        labelList momentumOrder(nDims, 0);
        momentumOrder[sizeCmpt] = 1;
        momentumOrder[velocityIndexes[cmpt]] = 1;

        if
        (
            !quadrature_.moments().found(sizeOrder)
         || !quadrature_.moments().found(momentumOrder)
        )
        {
            continue;
        }

        const volScalarField& mk = quadrature_.moments()(sizeOrder);
        const volScalarField& mu = quadrature_.moments()(momentumOrder);
        volScalarField& moment = quadrature_.moments()[mi];

        forAll(moment, celli)
        {
            const scalar s = share[celli];

            if (s <= 0 || m1[celli] <= 0)
            {
                continue;
            }

            moment[celli] =
                (1 - s)*moment[celli] + s*mk[celli]*mu[celli]/m1[celli];
            changed = true;
        }

        moment.correctBoundaryConditions();
    }

    if (returnReduce(changed, orOp<bool>()))
    {
        quadrature_.updateQuadrature();
        correct();
    }
}


void Foam::dispersedPhase::integratePressureWork()
{
    if (!energy())
    {
        return;
    }

    nodesAhead_ = true;

    const fvMesh& mesh = this->mesh();
    const scalar deltaT = mesh.time().deltaTValue();
    const volScalarField& p = thermo_->p();

    // The rate of change of the pressure along the path of a node, its
    // change over the step plus its gradient along the velocity of the
    // node: dh_i = dt (dp/dt + U_i & grad(p))/rho_i
    const scalarField dpdt
    (
        (p.primitiveField() - p.oldTime().primitiveField())/deltaT
    );

    const volVectorField gradp(fvc::grad(p));

    forAll(quadrature_.nodes(), nodei)
    {
        volVelocityNode& node = quadrature_.nodes()[nodei];

        const scalarField& w = node.weight().primitiveField();
        scalarField& h = node.abscissae()[enthalpyIndex_].primitiveFieldRef();

        const scalarField& rhoi = rhos_[nodei].primitiveField();
        const vectorField& Ui = Us_[nodei].primitiveField();

        forAll(h, celli)
        {
            if (w[celli] > 0)
            {
                h[celli] +=
                    deltaT
                   *(dpdt[celli] + (Ui[celli] & gradp[celli]))/rhoi[celli];
            }
        }
    }

    correctNodeThermo();

    // The volume fractions and the diameters of the nodes follow their new
    // densities, so that the exchanges of the step read them at the state
    // the work left; read before it, a fraction would go with a density
    // after it
    forAll(quadrature_.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];
        const volScalarField& size = node.abscissae()[sizeIndex_];

        alphas_[nodei] = nodeAlpha(nodei);
        ds_[nodei] =
            Foam::min
            (
                Foam::max(bubbleDiameter(size, rho(nodei)), minD_),
                maxD_
            );
    }
}


Foam::tmp<Foam::volScalarField>
Foam::dispersedPhase::pressureWorkVolume(const label nodei) const
{
    // The work heats the node by dh_i = dp/rho_i (integratePressureWork),
    // which expands it at the pressure by (d alpha_i/d h_i)_p dh_i: per unit
    // dp, alpha_i beta_i/(rho_i Cp_i), with beta_i = -(d ln rho_i/d T_i)_p
    // the thermal expansion of its gas (1/T_i for a perfect gas) and Cp_i
    // its heat capacity, at the state the node has; zero where it carries
    // nothing
    const fvMesh& mesh = this->mesh();

    tmp<volScalarField> tV
    (
        volScalarField::New
        (
            IOobject::groupName
            (
                "pressureWorkVolume",
                IOobject::groupName(name_, Foam::name(nodei))
            ),
            mesh,
            dimensionedScalar(inv(dimPressure), 0)
        )
    );

    if (!energy())
    {
        return tV;
    }

    const volVelocityNode& node = quadrature_.nodes()[nodei];
    const scalarField& w = node.weight().primitiveField();
    const scalarField& size = node.abscissae()[sizeIndex_].primitiveField();
    const scalarField& p = thermo_->p().primitiveField();
    const scalarField& T = Ts_[nodei].primitiveField();
    const scalarField& rho = rhos_[nodei].primitiveField();
    const scalarField& alpha = alphas_[nodei].primitiveField();
    const scalarField Cpi(Cp(nodei)().primitiveField());

    // beta_i by a central difference: the density of the node at the
    // pressure correctNodeThermo takes it at and at temperatures 1e-6 of
    // its own above and below
    const scalar eps = 1e-6;
    const scalarField Tplus((1 + eps)*T);
    const scalarField Tminus((1 - eps)*T);
    scalarField rhoPlus(rho);
    scalarField rhoMinus(rho);

    if (composition_)
    {
        scalarField Y;

        forAll(rho, celli)
        {
            if (w[celli] <= 0)
            {
                continue;
            }

            nodeComposition(nodei, celli, -1, Y);

            rhoPlus[celli] =
                nodeRho
                (
                    size[celli],
                    p[celli],
                    rho[celli],
                    [&](const scalar pi)
                    {
                        return mixtureRho(Y, pi, Tplus[celli]);
                    }
                );

            rhoMinus[celli] =
                nodeRho
                (
                    size[celli],
                    p[celli],
                    rho[celli],
                    [&](const scalar pi)
                    {
                        return mixtureRho(Y, pi, Tminus[celli]);
                    }
                );
        }
    }
    else
    {
        const labelList cells(identity(mesh.nCells()));

        nodeRhoEoS(w, size, p, Tplus, cells, rhoPlus);
        nodeRhoEoS(w, size, p, Tminus, cells, rhoMinus);
    }

    scalarField& V = tV.ref().primitiveFieldRef();

    forAll(V, celli)
    {
        if
        (
            w[celli] > 0
         && alpha[celli] > 0
         && rho[celli] > 0
         && Cpi[celli] > 0
        )
        {
            const scalar beta =
                (rhoMinus[celli] - rhoPlus[celli])
               /(2*eps*T[celli]*rho[celli]);

            V[celli] = alpha[celli]*beta/(rho[celli]*Cpi[celli]);
        }
    }

    return tV;
}


Foam::PtrList<Foam::volScalarField>
Foam::dispersedPhase::heatExchangeCoefficients
(
    const PtrList<volScalarField>& Ks
) const
{
    const scalar deltaT = mesh().time().deltaTValue();

    PtrList<volScalarField> Keffs(nNodes());

    forAll(Keffs, nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];

        Keffs.set
        (
            nodei,
            volScalarField::New
            (
                IOobject::groupName
                (
                    "Keff",
                    IOobject::groupName(name_, Foam::name(nodei))
                ),
                mesh(),
                dimensionedScalar(Ks[nodei].dimensions(), 0)
            )
        );

        if (!energy())
        {
            continue;
        }

        const scalarField& w = node.weight().primitiveField();
        const scalarField& m = node.abscissae()[sizeIndex_].primitiveField();
        const scalarField& Ki = Ks[nodei].primitiveField();
        const scalarField Cpi(Cp(nodei)().primitiveField());

        scalarField& Keff = Keffs[nodei].primitiveFieldRef();

        forAll(Keff, celli)
        {
            const scalar massCp =
                Foam::max(w[celli], scalar(0))
               *Foam::max(m[celli], scalar(0))
               *Cpi[celli];

            if (massCp > VSMALL && Ki[celli] > 0)
            {
                Keff[celli] =
                    -massCp*std::expm1(-Ki[celli]/massCp*deltaT)/deltaT;
            }
        }
    }

    return Keffs;
}


Foam::PtrList<Foam::volScalarField> Foam::dispersedPhase::heatExchangeShares
(
    const PtrList<volScalarField>& Keffs
) const
{
    const scalar deltaT = mesh().time().deltaTValue();

    PtrList<volScalarField> shares(nNodes());

    forAll(shares, nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];

        shares.set
        (
            nodei,
            volScalarField::New
            (
                IOobject::groupName
                (
                    "heatExchangeShare",
                    IOobject::groupName(name_, Foam::name(nodei))
                ),
                mesh(),
                dimensionedScalar(dimless, 0)
            )
        );

        if (!energy())
        {
            continue;
        }

        const scalarField& w = node.weight().primitiveField();
        const scalarField& m = node.abscissae()[sizeIndex_].primitiveField();
        const scalarField& Keff = Keffs[nodei].primitiveField();
        const scalarField Cpi(Cp(nodei)().primitiveField());

        scalarField& share = shares[nodei].primitiveFieldRef();

        forAll(share, celli)
        {
            const scalar mass =
                Foam::max(w[celli], scalar(0))*Foam::max(m[celli], scalar(0));

            const scalar massCp = mass*Cpi[celli];

            if (massCp <= VSMALL || Keff[celli] <= 0)
            {
                continue;
            }

            // 1 - exp(-K dt/(m Cp)), at most one, where Keff was built on
            // the mass and heat capacity the node has now; the share is not
            // bounded otherwise
            share[celli] = Keff[celli]*deltaT/massCp;
        }
    }

    return shares;
}


void Foam::dispersedPhase::massTransferShares
(
    const PtrList<volScalarField>& Ks,
    const PtrList<volScalarField>& solubilities,
    const labelList& gasSpecies,
    const volScalarField& rhoL,
    PtrList<volScalarField>& S,
    PtrList<volScalarField>& K
)
{
    massTransferShares
    (
        Ks,
        List<PtrList<volScalarField>>(gasSpecies.size()),
        solubilities,
        gasSpecies,
        rhoL,
        S,
        K
    );
}


void Foam::dispersedPhase::massTransferShares
(
    const PtrList<volScalarField>& Ks,
    const List<PtrList<volScalarField>>& enhancements,
    const PtrList<volScalarField>& solubilities,
    const labelList& gasSpecies,
    const volScalarField& rhoL,
    PtrList<volScalarField>& S,
    PtrList<volScalarField>& K
)
{
    // The arguments, for the species that dissolve in the order of
    // gasSpecies:
    //   Ks            the coefficient of the liquid side of every node
    //                 (k_L a) [1/s]
    //   enhancements  for every species, a factor of every node on its
    //                 coefficient; none where the list is empty
    //   solubilities  k_j of every species at the temperature of the
    //                 interface
    //   gasSpecies    the index of every species in the gas
    //   rhoL          the density of the liquid
    //   S, K          set to the source S_j - K_j Y_L,j of every species
    //                 in the liquid [kg/m^3/s]
    const scalar deltaT = mesh().time().deltaTValue();
    const label nTransfer = gasSpecies.size();

    S.setSize(nTransfer);
    K.setSize(nTransfer);

    forAll(S, t)
    {
        S.set
        (
            t,
            volScalarField::New
            (
                "S",
                mesh(),
                dimensionedScalar(dimDensity/dimTime, 0)
            )
        );

        K.set
        (
            t,
            volScalarField::New
            (
                "K",
                mesh(),
                dimensionedScalar(dimDensity/dimTime, 0)
            )
        );
    }

    massSpecies_ = gasSpecies;
    massSolubilities_.setSize(nTransfer);
    massShares_.setSize(nNodes());

    forAll(massSolubilities_, t)
    {
        massSolubilities_[t] = solubilities[t].primitiveField();
    }

    if (!composition_)
    {
        return;
    }

    forAll(quadrature_.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];

        const scalarField& w = node.weight().primitiveField();
        const scalarField& m = node.abscissae()[sizeIndex_].primitiveField();
        const scalarField& alphai = alphas_[nodei].primitiveField();
        const scalarField& Ki = Ks[nodei].primitiveField();

        massShares_[nodei].setSize(nTransfer);

        // The composition of the node in every cell, clipped to [0, 1] and
        // normalised, which exchangeMass takes the masses of the species
        // from: the sink of the liquid and what the nodes give up then agree
        // by construction, where on the raw fractions they would agree only
        // where those sum to one
        List<scalarField> Ynorm(nTransfer, scalarField(w.size(), Zero));
        scalarField Ynode;

        forAll(w, celli)
        {
            nodeComposition(nodei, celli, -1, Ynode);

            forAll(gasSpecies, t)
            {
                Ynorm[t][celli] = Ynode[gasSpecies[t]];
            }
        }

        forAll(gasSpecies, t)
        {
            const scalarField& Y = Ynorm[t];

            const scalarField& k = massSolubilities_[t];

            scalarField& share = massShares_[nodei][t];
            share.setSize(w.size());
            share = 0;

            scalarField& St = S[t].primitiveFieldRef();
            scalarField& Kt = K[t].primitiveFieldRef();

            forAll(share, celli)
            {
                if (w[celli] <= 0 || alphai[celli] <= VSMALL || Ki[celli] <= 0)
                {
                    continue;
                }

                // The mass of the species in the node per unit volume
                const scalar M =
                    w[celli]*Foam::max(m[celli], scalar(0))*Y[celli];

                // The coefficient of the node, times the factor of the
                // species where there is one
                const scalar E =
                    enhancements[t].size()
                  ? enhancements[t][nodei][celli]
                  : 1.0;

                const scalar lambda = E*Ki[celli]*k[celli]/alphai[celli];

                share[celli] = -std::expm1(-lambda*deltaT);

                St[celli] += share[celli]*M/deltaT;
                Kt[celli] +=
                    share[celli]*alphai[celli]*rhoL[celli]
                   /(k[celli]*deltaT);
            }
        }
    }
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::exchangeMass
(
    const PtrList<volScalarField>& YL,
    const volScalarField& rhoL,
    const scalarList& dHc,
    volScalarField& enthalpy,
    PtrList<volScalarField>& removed
)
{
    // The moments are left to be rebuilt from the nodes. The arguments, the
    // species that dissolve in the order of massTransferShares:
    //   YL        their mass fractions in the liquid at the end of the step
    //   rhoL      the density of the liquid
    //   dHc       the enthalpy of formation of every species of the gas less
    //             that of the species of the liquid it goes to, the heat of
    //             solution the thermos imply
    //   enthalpy  set to the enthalpy the liquid receives [W/m^3], the
    //             sensible one of the gas at the temperature of the node
    //             plus dHc
    //   removed   set to the mass of every species of the gas the liquid
    //             receives from the nodes removed [kg/m^3/s]
    const fvMesh& mesh = this->mesh();
    const scalar deltaT = mesh.time().deltaTValue();
    const volScalarField& p = thermo_->p();

    tmp<volScalarField> tGamma
    (
        volScalarField::New
        (
            IOobject::groupName("Gamma", name_),
            mesh,
            dimensionedScalar(dimDensity/dimTime, 0)
        )
    );

    enthalpy = dimensionedScalar(dimPower/dimVolume, 0);

    if (!composition_)
    {
        return tGamma;
    }

    nodesAhead_ = true;

    const label nSpecies = composition_->species().size();

    removed.setSize(nSpecies);

    forAll(removed, j)
    {
        removed.set
        (
            j,
            volScalarField::New
            (
                "removed",
                mesh,
                dimensionedScalar(dimDensity/dimTime, 0)
            )
        );
    }

    scalarField& Gamma = tGamma.ref().primitiveFieldRef();
    scalarField& H = enthalpy.primitiveFieldRef();

    const scalar pi = constant::mathematical::pi;

    scalarField Y(nSpecies);
    scalarField M(nSpecies);

    forAll(quadrature_.nodes(), nodei)
    {
        volVelocityNode& node = quadrature_.nodes()[nodei];

        scalarField& w = node.weight().primitiveFieldRef();
        scalarField& m = node.abscissae()[sizeIndex_].primitiveFieldRef();
        scalarField& h = node.abscissae()[enthalpyIndex_].primitiveFieldRef();

        const scalarField& T = Ts_[nodei].primitiveField();
        const scalarField& rhoi = rhos_[nodei].primitiveField();
        const scalarField& alphai = alphas_[nodei].primitiveField();

        forAll(w, celli)
        {
            if (w[celli] <= 0)
            {
                continue;
            }

            const scalar mass = w[celli]*Foam::max(m[celli], scalar(0));

            // The masses of the species of the node per unit volume
            nodeComposition(nodei, celli, -1, Y);
            M = mass*Y;

            // What the liquid took of every species that dissolves: the
            // share of the difference to the equilibrium with its final
            // concentration, no more than the node holds
            scalar dMass = 0;
            scalar dH = 0;

            forAll(massSpecies_, t)
            {
                const label j = massSpecies_[t];
                const scalar share = massShares_[nodei][t][celli];

                if (share <= 0)
                {
                    continue;
                }

                const scalar Meq =
                    alphai[celli]*rhoL[celli]*YL[t][celli]
                   /massSolubilities_[t][celli];

                const scalar dM =
                    Foam::min(share*(M[j] - Meq), M[j]);

                M[j] -= dM;
                dMass += dM;
                dH += dM*(composition_->Hs(j, p[celli], T[celli]) + dHc[j]);
            }

            Gamma[celli] += dMass/deltaT;
            H[celli] += dH/deltaT;

            const scalar newMass = sum(M);

            // A node below the mass of a bubble of diameter minD is removed,
            // its mass and enthalpy to the liquid
            const scalar floorMass =
                w[celli]*rhoi[celli]*pi/6.0*pow3(minD_.value());

            if (newMass <= floorMass)
            {
                forAll(M, j)
                {
                    removed[j][celli] += M[j]/deltaT;
                    Gamma[celli] += M[j]/deltaT;
                    H[celli] +=
                        M[j]
                       *(composition_->Hs(j, p[celli], T[celli]) + dHc[j])
                       /deltaT;
                }

                w[celli] = 0;
                m[celli] = 0;

                forAll(M, j)
                {
                    node.abscissae()[speciesIndex_ + j][celli] = Y[j];
                }

                continue;
            }

            // The node with what it keeps, at its temperature: its enthalpy
            // is that of its new composition there
            m[celli] = newMass/w[celli];

            forAll(M, j)
            {
                Y[j] = M[j]/newMass;
                node.abscissae()[speciesIndex_ + j][celli] = Y[j];
            }

            h[celli] = mixtureHs(Y, p[celli], T[celli]);
        }
    }

    return tGamma;
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::evaporate
(
    const label jv,
    const volScalarField& cvStar,
    const volScalarField& TL,
    const PtrList<volScalarField>& blendWeights,
    const scalar Sh,
    const scalar Sc,
    const scalar dHc,
    volScalarField& enthalpy
)
{
    if (!composition_)
    {
        FatalErrorInFunction
            << "The bubbles of phase " << name_ << " carry no composition: "
            << "the solvent cannot evaporate into them." << nl
            << exit(FatalError);
    }

    nodesAhead_ = true;

    // The arguments:
    //   jv            the vapour, the species of the gas named as the
    //                 solvent
    //   cvStar        the density of the vapour in equilibrium with the
    //                 liquid at the interface [kg/m^3]
    //   TL            the temperature of the liquid
    //   blendWeights  the weight w_i of every node dispersed in the liquid
    //                 in the blend of the pair, in [0, 1]
    //   Sh, Sc        the Sherwood and Schmidt numbers of the vapour in the
    //                 gas
    //   dHc           the enthalpy of formation of the vapour less that of
    //                 the solvent
    //   enthalpy      set to the enthalpy the liquid receives [W/m^3], which
    //                 carries dHc, the latent heat of the thermos
    // The vapour of node i relaxes towards alpha_i cvStar by the share
    // 1 - exp(-w_i 6 kG dt/d_i), kG = Sh D/d_i, D = mu_i/(rho_i Sc). The mass
    // the liquid receives is negative where it evaporates. The moments are
    // left to be rebuilt from the nodes.
    const fvMesh& mesh = this->mesh();
    const scalar deltaT = mesh.time().deltaTValue();
    const volScalarField& p = thermo_->p();
    const scalar pi = constant::mathematical::pi;

    tmp<volScalarField> tGamma
    (
        volScalarField::New
        (
            IOobject::groupName("GammaEvaporation", name_),
            mesh,
            dimensionedScalar(dimDensity/dimTime, 0)
        )
    );

    scalarField& Gamma = tGamma.ref().primitiveFieldRef();
    scalarField& H = enthalpy.primitiveFieldRef();

    H = 0;

    const label nSpecies = composition_->species().size();
    scalarField Y(nSpecies);
    scalarField M(nSpecies);

    forAll(quadrature_.nodes(), nodei)
    {
        volVelocityNode& node = quadrature_.nodes()[nodei];

        const scalarField& w = node.weight().primitiveField();
        scalarField& m = node.abscissae()[sizeIndex_].primitiveFieldRef();
        scalarField& h = node.abscissae()[enthalpyIndex_].primitiveFieldRef();

        const scalarField& Ti = Ts_[nodei].primitiveField();
        const scalarField& rhoi = rhos_[nodei].primitiveField();
        const scalarField& alphai = alphas_[nodei].primitiveField();
        const scalarField& di = ds_[nodei].primitiveField();
        const scalarField& wi = blendWeights[nodei].primitiveField();

        // The viscosity of the gas of the node, its own with nodeTransport
        const volScalarField muG(mu(nodei));

        forAll(w, celli)
        {
            if (w[celli] <= 0 || di[celli] <= 0)
            {
                continue;
            }

            const scalar mass = w[celli]*Foam::max(m[celli], scalar(0));

            nodeComposition(nodei, celli, -1, Y);
            M = mass*Y;

            // The resistance of the gas inside the bubble, on the area of
            // the bubbles surrounded by liquid, and the share of the step,
            // in [0, 1]: with alpha_i cvStar >= 0 the node gives up no more
            // than its vapour
            const scalar D = muG[celli]/(rhoi[celli]*Sc);
            const scalar kG = Sh*D/di[celli];
            const scalar share =
                -std::expm1(-wi[celli]*6*kG*deltaT/di[celli]);

            scalar dM = share*(alphai[celli]*cvStar[celli] - M[jv]);

            // Condensation leaves the node no smaller than a bubble of
            // diameter minD
            const scalar floorMass =
                w[celli]*rhoi[celli]*pi/6.0*pow3(minD_.value());

            dM = Foam::max(dM, Foam::min(floorMass - mass, scalar(0)));

            if (dM == 0)
            {
                continue;
            }

            if (dM > 0)
            {
                // The vapour enters at the temperature of the liquid, and
                // the liquid gives up its latent heat with it
                const scalar hv = composition_->Hs(jv, p[celli], TL[celli]);

                h[celli] = (mass*h[celli] + dM*hv)/(mass + dM);
                H[celli] -= dM*(hv + dHc)/deltaT;
            }
            else
            {
                // The vapour leaves at the temperature of the node, which
                // keeps it, and gives the liquid its latent heat
                const scalar hv = composition_->Hs(jv, p[celli], Ti[celli]);

                H[celli] -= dM*(hv + dHc)/deltaT;
            }

            Gamma[celli] -= dM/deltaT;

            M[jv] += dM;

            const scalar newMass = sum(M);

            m[celli] = newMass/w[celli];

            forAll(M, j)
            {
                Y[j] = M[j]/newMass;
                node.abscissae()[speciesIndex_ + j][celli] = Y[j];
            }

            if (dM < 0)
            {
                h[celli] = mixtureHs(Y, p[celli], Ti[celli]);
            }
        }
    }

    correct();

    return tGamma;
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::evaporateThermal
(
    const label jv,
    const std::function<scalar(scalar)>& pSat,
    const std::function<scalar(scalar)>& TSat,
    const volScalarField& xs,
    const volScalarField& TL,
    const volScalarField& CL,
    const volScalarField& ML,
    const PtrList<volScalarField>& KLs,
    const PtrList<volScalarField>& KGs,
    const scalar Sh,
    const scalar Sc,
    const basicSpecieMixture& liquidComposition,
    const label solvent,
    const scalar dHc,
    volScalarField& enthalpy,
    volScalarField& dmdtdp,
    volScalarField& Ti,
    PtrList<volScalarField>& keptShares
)
{
    if (!composition_)
    {
        FatalErrorInFunction
            << "The bubbles of phase " << name_ << " carry no composition: "
            << "the solvent cannot evaporate into them." << nl
            << exit(FatalError);
    }

    nodesAhead_ = true;

    // The arguments:
    //   jv          the vapour, a species of the gas
    //   pSat, TSat  the vapour pressure of the solvent and its inverse
    //   xs          the mole fraction of the solvent in the liquid
    //   TL          the temperature of the liquid
    //   CL, ML      its heat capacity and its mass per unit volume of the
    //               mixture, which bound the heat and the vapour it gives
    //   KLs, KGs    the heat transfer coefficients of the liquid and gas
    //               sides of every node per unit volume [W/m^3/K]
    //   Sh, Sc      the Sherwood and Schmidt numbers of the vapour in the gas
    //   liquidComposition, solvent
    //               the thermo of the liquid and the index of the solvent in
    //               it, for the latent heat
    //   dHc         as in evaporate
    //   enthalpy    set to the enthalpy the liquid receives [W/m^3]: that of
    //               the vapour crossing, with dHc, and the heat of the gas
    //               side
    //   dmdtdp      set to the derivative of the mass the liquid receives
    //               with respect to the pressure
    //   Ti          set to the interface temperature of the last node that
    //               exchanged in each cell, elsewhere left as given
    //   keptShares  set to the share of a heat given every node before the
    //               exchange that its gas keeps through it: one less the
    //               share the gas side relaxes it by, times the ratio of its
    //               mass after to before where vapour condenses
    // The moments are left to be rebuilt from the nodes.
    const fvMesh& mesh = this->mesh();
    const scalar deltaT = mesh.time().deltaTValue();
    const volScalarField& p = thermo_->p();
    const scalar pi = constant::mathematical::pi;

    // A node that exchanges nothing keeps all of a heat given it
    keptShares.setSize(nNodes());

    forAll(keptShares, nodei)
    {
        keptShares.set
        (
            nodei,
            volScalarField::New
            (
                IOobject::groupName
                (
                    "evaporationKeptShare",
                    IOobject::groupName(name_, Foam::name(nodei))
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        );
    }

    tmp<volScalarField> tGamma
    (
        volScalarField::New
        (
            IOobject::groupName("GammaEvaporation", name_),
            mesh,
            dimensionedScalar(dimDensity/dimTime, 0)
        )
    );

    scalarField& Gamma = tGamma.ref().primitiveFieldRef();
    scalarField& H = enthalpy.primitiveFieldRef();
    scalarField& dGdp = dmdtdp.primitiveFieldRef();
    scalarField& TiField = Ti.primitiveFieldRef();

    H = 0;
    dGdp = 0;

    const label nSpecies = composition_->species().size();
    const scalar Wv = composition_->W(jv);
    scalarField Y(nSpecies);
    scalarField M(nSpecies);

    // The latent heat of the thermos at a temperature: the enthalpy of
    // formation of the vapour less that of the solvent, with their
    // sensible enthalpies
    auto latentHeat = [&](const scalar pc, const scalar T)
    {
        return
            dHc
          + composition_->Hs(jv, pc, T)
          - liquidComposition.Hs(solvent, pc, T);
    };

    // The coefficient of the liquid side of every node bounded by the heat
    // capacity C of the liquid over the step, C (1 - exp(-K dt/C))/dt, and
    // their sum over the nodes scaled down to no more than C/dt
    List<scalarField> KeffLs(nNodes());
    scalarField KeffLSum(mesh.nCells(), Zero);

    forAll(KeffLs, nodei)
    {
        KeffLs[nodei].setSize(mesh.nCells(), Zero);

        const scalarField& KL = KLs[nodei].primitiveField();
        scalarField& KeffL = KeffLs[nodei];

        forAll(KeffL, celli)
        {
            if (CL[celli] > VSMALL && KL[celli] > 0)
            {
                KeffL[celli] =
                    -CL[celli]*std::expm1(-KL[celli]/CL[celli]*deltaT)/deltaT;
            }
        }

        KeffLSum += KeffL;
    }

    forAll(KeffLSum, celli)
    {
        if (KeffLSum[celli]*deltaT > CL[celli])
        {
            const scalar scale = CL[celli]/(KeffLSum[celli]*deltaT);

            forAll(KeffLs, nodei)
            {
                KeffLs[nodei][celli] *= scale;
            }
        }
    }

    // The liquid every cell still has for the nodes to evaporate, in turn
    scalarField liquidLeft(ML.primitiveField());

    forAll(quadrature_.nodes(), nodei)
    {
        volVelocityNode& node = quadrature_.nodes()[nodei];

        scalarField& w = node.weight().primitiveFieldRef();
        scalarField& m = node.abscissae()[sizeIndex_].primitiveFieldRef();
        scalarField& h = node.abscissae()[enthalpyIndex_].primitiveFieldRef();

        const scalarField& Tg = Ts_[nodei].primitiveField();
        const scalarField& rhoi = rhos_[nodei].primitiveField();
        const scalarField& alphai = alphas_[nodei].primitiveField();
        const scalarField& di = ds_[nodei].primitiveField();
        const scalarField Cpi(Cp(nodei)().primitiveField());
        const scalarField& KG = KGs[nodei].primitiveField();
        const scalarField& KeffL = KeffLs[nodei];

        // The viscosity of the gas of the node, its own with nodeTransport
        const volScalarField muG(mu(nodei));

        forAll(w, celli)
        {
            if (w[celli] <= 0 || di[celli] <= 0)
            {
                continue;
            }

            const scalar mass = w[celli]*Foam::max(m[celli], scalar(0));

            if (mass <= 0)
            {
                continue;
            }

            const scalar pc = p[celli];
            const scalar Tl = TL[celli];
            const scalar Tgi = Tg[celli];
            const scalar xsc = Foam::max(xs[celli], SMALL);

            nodeComposition(nodei, celli, -1, Y);
            M = mass*Y;

            // The mole fraction of the vapour in the node, and the mean
            // molar mass of what is not vapour
            scalar moles = 0;

            forAll(Y, j)
            {
                moles += Y[j]/composition_->W(j);
            }

            const scalar Yb = Y[jv];
            const scalar xb = Y[jv]/Wv/moles;
            const scalar molesNc = moles - Y[jv]/Wv;
            const scalar Wnc = molesNc > VSMALL ? (1 - Yb)/molesNc : Wv;

            // The coefficient of the side of the gas, bounded by the heat
            // capacity of the node over the step
            const scalar CG = mass*Cpi[celli];
            const scalar KeffG =
                CG > VSMALL && KG[celli] > 0
              ? -CG*std::expm1(-KG[celli]/CG*deltaT)/deltaT
              : 0;

            const scalar KeffLc = KeffL[celli];

            // The share of the difference of the node to the interface the
            // gas side relaxes it by over the step
            scalar gasShare = KeffG > 0 ? KeffG*deltaT/CG : 0;

            // The temperature a liquid of this composition boils at, and
            // its change with the pressure, by a difference of 1e-6 of p
            const scalar Tsat = TSat(pc/xsc);
            const scalar dTsatdp =
                (TSat(pc/xsc*(1 + 1e-6)) - Tsat)/(pc*1e-6);

            // The Stefan flow of the vapour through the gas at an interface
            // temperature T, per unit volume of the mixture
            const scalar D = muG[celli]/(rhoi[celli]*Sc);
            const scalar kG = Sh*D/di[celli];
            const scalar kGrho = 6*alphai[celli]/di[celli]*kG*rhoi[celli];

            auto Yi = [&](const scalar T)
            {
                const scalar xi =
                    Foam::min(xsc*pSat(T)/pc, 1 - 1e-12);

                return xi*Wv/(xi*Wv + (1 - xi)*Wnc);
            };

            auto mdotOf = [&](const scalar T)
            {
                return kGrho*Foam::log((1 - Yb)/(1 - Yi(T)));
            };

            auto balance = [&](const scalar T)
            {
                return
                    KeffLc*(Tl - T) + KeffG*(Tgi - T)
                  - latentHeat(pc, T)*mdotOf(T);
            };

            scalar T = Tsat;
            scalar mdot = 0;

            // A node of pure vapour, 1 - x_b < 1e-6, has no resistance of
            // the gas: its interface is at saturation and the heat gives the
            // rate. So is one whose gas lets the vapour through faster than
            // the heat arrives, the balance still positive at (1 - 1e-9) Tsat
            bool saturated = 1 - xb < 1e-6;

            if (!saturated)
            {
                const scalar Thi = Tsat*(1 - 1e-9);

                if (balance(Thi) >= 0)
                {
                    saturated = true;
                }
                else
                {
                    // Below the dew point of the node the vapour condenses,
                    // and below both temperatures the heat flows in: the
                    // balance is positive there and falls with T. The lower
                    // end of the bracket moves down in steps of 50 K to where
                    // it is
                    scalar Tlo = Foam::min(Tl, Tgi) - 1;

                    if (xb > 0)
                    {
                        Tlo = Foam::min(Tlo, TSat(xb*pc/xsc) - 1);
                    }

                    while (balance(Tlo) < 0 && Tlo > 50)
                    {
                        Tlo -= 50;
                    }

                    scalar a = Tlo;
                    scalar b = Thi;

                    for (label iter = 0; iter < 100; iter++)
                    {
                        T = 0.5*(a + b);

                        if (balance(T) > 0)
                        {
                            a = T;
                        }
                        else
                        {
                            b = T;
                        }

                        if (b - a < 1e-10*b)
                        {
                            break;
                        }
                    }

                    T = 0.5*(a + b);
                    mdot = mdotOf(T);
                }
            }

            scalar qL = KeffLc*(Tl - T);
            scalar qG = KeffG*(Tgi - T);

            if (saturated)
            {
                mdot = (qL + qG)/latentHeat(pc, T);
            }

            scalar dM = mdot*deltaT;

            // A node that condensation would take below the mass of a bubble
            // of diameter minD loses no more than its vapour, and is removed,
            // its vapour to the liquid, where it is vapour alone; the heats
            // are scaled with the mass
            const scalar floorMass =
                w[celli]*rhoi[celli]*pi/6.0*pow3(minD_.value());

            const scalar dMFree = dM;
            bool gone = false;

            if (dM < 0 && mass + dM < floorMass)
            {
                gone = M[jv] >= mass*(1 - SMALL);
                dM = gone ? -mass : Foam::max(dM, -M[jv]);
            }
            else if (dM > 0)
            {
                // Evaporation takes no more than the liquid there is
                dM = Foam::min(dM, Foam::max(liquidLeft[celli], scalar(0)));
                liquidLeft[celli] -= dM;
            }

            if (dM != dMFree && dMFree != 0)
            {
                const scalar scale = dM/dMFree;
                qL *= scale;
                qG *= scale;
                gasShare *= scale;
            }
            else if (saturated)
            {
                // The rate falls as the pressure raises the saturation
                // temperature: the mass the liquid receives grows with it
                dGdp[celli] +=
                    (KeffLc + KeffG)*dTsatdp/latentHeat(pc, T);
            }

            if (dM == 0 && qL == 0 && qG == 0)
            {
                continue;
            }

            TiField[celli] = T;

            // The gas gives the interface the heat of its side. Vapour that
            // enters comes at the interface temperature and is mixed into
            // the node; vapour that leaves takes the enthalpy of the node,
            // which then keeps its temperature however little is left of it
            // (at the interface temperature the difference would stay in what
            // remains). The liquid receives the enthalpy of the vapour that
            // crosses, with dHc, and the heat of the gas side.
            const scalar hv = composition_->Hs(jv, pc, T);
            const scalar newMass = mass + dM;
            const scalar hNode = h[celli] - qG*deltaT/mass;
            const scalar hCrossing = dM > 0 ? hv : hNode;

            // An interface outside [TMin, TMax], or a node left with an
            // enthalpy outside those of its composition at TMin and TMax,
            // stops the run with what the balance was given, before the node
            // takes it
            const scalar hMin = mixtureHs(Y, pc, TMin_);
            const scalar hMax = mixtureHs(Y, pc, TMax_);

            if (T < TMin_ || T > TMax_ || hNode < hMin || hNode > hMax)
            {
                FatalErrorInFunction
                    << "Node " << nodei << " of phase " << name_ << " in cell "
                    << celli << " at " << this->mesh().C()[celli]
                    << ": interface or node outside the temperature range of "
                    << "the thermo of the gas, TMin = " << TMin_ << " K, "
                    << "TMax = " << TMax_ << " K" << nl
                    << "    interface: T = " << T << " K; node: enthalpy = "
                    << hNode << " J/kg, at TMin = " << hMin << " J/kg, at "
                    << "TMax = " << hMax << " J/kg, before = " << h[celli]
                    << nl
                    << "    liquid: T = " << Tl << " K, K = " << KeffLc
                    << "; node: T = " << Tgi << " K, K = " << KeffG << nl
                    << "    p = " << pc << " Pa, solvent mole fraction = "
                    << xsc << ", Tsat = " << Tsat << " K, "
                    << (saturated ? "saturated" : "solved") << nl
                    << "    mass = " << mass << " kg/m^3, change = " << dM
                    << ", heats = " << qL << ", " << qG << " W/m^3" << nl
                    << "    TMin and TMax are entries of phase " << name_
                    << " in constant/phaseProperties" << nl
                    << exit(FatalError);
            }

            Gamma[celli] -= dM/deltaT;
            H[celli] += -dM*(hCrossing + dHc)/deltaT + qG;

            M[jv] += dM;

            if (gone)
            {
                w[celli] = 0;
                m[celli] = 0;
                continue;
            }

            h[celli] = (mass*hNode + dM*hCrossing)/newMass;

            // What the gas keeps of a heat given the node before the
            // exchange, which its volume follows: the gas side takes the
            // share it relaxes the node by; vapour that enters dilutes the
            // temperature of the node but not that heat, whose volume, R/Cp
            // of the gas over p for an ideal gas, does not depend on the mass
            // that shares it; vapour that condenses takes its share of it
            keptShares[nodei][celli] =
                (1 - gasShare)*(dM < 0 ? newMass/mass : scalar(1));

            m[celli] = newMass/w[celli];

            forAll(M, j)
            {
                Y[j] = M[j]/newMass;
                node.abscissae()[speciesIndex_ + j][celli] = Y[j];
            }
        }
    }


    correct();

    return tGamma;
}


void Foam::dispersedPhase::nucleate
(
    const volScalarField& N,
    const volScalarField& m,
    const word& species,
    const volScalarField& h,
    const volVectorField& U
)
{
    checkMomentsCurrent("the nucleation");

    if (!composition_)
    {
        FatalErrorInFunction
            << "The bubbles of phase " << name_ << " carry no composition: "
            << "the nuclei of species " << species << " cannot join them."
            << nl << exit(FatalError);
    }

    const label jN = composition_->species().find(species);

    if (jN < 0)
    {
        FatalErrorInFunction
            << "The gas of phase " << name_ << " has no species " << species
            << ", which its nuclei are made of: its species are "
            << composition_->species() << "." << nl << exit(FatalError);
    }

    const scalar deltaT = mesh().time().deltaTValue();

    const volVelocityNode& node0 = quadrature_.nodes()[0];
    const labelList& scalarIndexes = node0.scalarIndexes();
    const labelList& velocityIndexes = node0.velocityIndexes();
    const labelListList& orders = quadrature_.momentOrders();
    const label nSpecies = composition_->species().size();

    auto integerPow = [](const scalar s, const label e)
    {
        scalar result = 1;

        for (label i = 0; i < e; i++)
        {
            result *= s;
        }

        return result;
    };

    forAll(quadrature_.moments(), mi)
    {
        volScalarField& moment = quadrature_.moments()[mi];
        const labelList& order = orders[mi];

        // A nucleus is its species alone: a moment of any other species has
        // nothing of it
        bool pure = true;

        for (label j = 0; j < nSpecies; j++)
        {
            if (j != jN && order[scalarIndexes[speciesIndex_ + j]] > 0)
            {
                pure = false;
            }
        }

        if (!pure)
        {
            continue;
        }

        const label kSize = order[scalarIndexes[sizeIndex_]];
        const label kEnthalpy = order[scalarIndexes[enthalpyIndex_]];

        forAll(moment, celli)
        {
            if (N[celli] <= 0)
            {
                continue;
            }

            scalar value =
                N[celli]*deltaT
               *integerPow(m[celli], kSize)
               *integerPow(h[celli], kEnthalpy);

            forAll(velocityIndexes, cmpt)
            {
                value *= integerPow(U[celli][cmpt], order[velocityIndexes[cmpt]]);
            }

            moment[celli] += value;
        }

        moment.correctBoundaryConditions();
    }

    quadrature_.updateQuadrature();
    correct();
}


void Foam::dispersedPhase::react()
{
    if (!chemistry_.valid())
    {
        return;
    }

    const scalar deltaT = mesh().time().deltaTValue();

    rhoReactionThermo& thermo = refCast<rhoReactionThermo>(thermo_());
    basicSpecieMixture& composition = thermo.composition();
    volScalarField& T = thermo.T();
    volScalarField& rho = thermo.rho();

    const label nSpecies = composition.species().size();

    // The state of the phase, which the thermo is given back after the
    // nodes have held theirs in it
    const scalarField T0(T.primitiveField());
    const scalarField rho0(rho.primitiveField());
    List<scalarField> Y0(nSpecies);

    forAll(Y0, j)
    {
        Y0[j] = composition.Y(j).primitiveField();
    }

    scalarField Y(nSpecies);

    forAll(quadrature_.nodes(), nodei)
    {
        volVelocityNode& node = quadrature_.nodes()[nodei];

        const scalarField& w = node.weight().primitiveField();
        const scalarField& Ti = Ts_[nodei].primitiveField();
        const scalarField& rhoi = rhos_[nodei].primitiveField();

        // The thermo holds the state of the node in every cell, where the
        // node carries anything; elsewhere the state of the phase
        forAll(w, celli)
        {
            if (w[celli] > 0)
            {
                nodeComposition(nodei, celli, -1, Y);

                forAll(Y, j)
                {
                    composition.Y(j)[celli] = Y[j];
                }

                T[celli] = Ti[celli];
                rho[celli] = rhoi[celli];
            }
            else
            {
                forAll(Y, j)
                {
                    composition.Y(j)[celli] = Y0[j][celli];
                }

                T[celli] = T0[celli];
                rho[celli] = rho0[celli];
            }
        }

        chemistry_->solve(deltaT);

        const volScalarField Qdot(chemistry_->Qdot());

        scalarField& h =
            node.abscissae()[enthalpyIndex_].primitiveFieldRef();

        forAll(w, celli)
        {
            if (w[celli] <= 0)
            {
                continue;
            }

            // The mass fractions change at the density of the node, which
            // conserves its mass, and its sensible enthalpy by the heat of
            // the reactions, which conserves its total enthalpy
            nodeComposition(nodei, celli, -1, Y);

            forAll(Y, j)
            {
                node.abscissae()[speciesIndex_ + j][celli] =
                    Y[j] + deltaT*chemistry_->RR(j)[celli]/rhoi[celli];
            }

            h[celli] += deltaT*Qdot[celli]/rhoi[celli];
        }
    }

    // The thermo of the phase as it was, which the nodes then rebuild
    T.primitiveFieldRef() = T0;
    rho.primitiveFieldRef() = rho0;

    forAll(Y0, j)
    {
        composition.Y(j).primitiveFieldRef() = Y0[j];
    }

    quadrature_.updateMoments();
    nodesAhead_ = false;
    correct();
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::heatNodes
(
    const volScalarField& Q,
    const volScalarField& Tmax
)
{
    // Q is a heat per unit volume and time, as that of a wall to the vapour
    // that dries it, and Tmax the temperature of the wall, which no node is
    // taken past: the vapour of a cell may be a few nuclei, which their
    // share of the heat would take far past it. The moments are left to be
    // rebuilt from the nodes.
    tmp<volScalarField> tQLeft
    (
        volScalarField::New
        (
            IOobject::groupName("QLeft", name_),
            Q.mesh(),
            dimensionedScalar(Q.dimensions(), 0)
        )
    );

    if (!energy())
    {
        tQLeft.ref() = Q;
        return tQLeft;
    }

    nodesAhead_ = true;

    scalarField& QLeft = tQLeft.ref().primitiveFieldRef();

    const scalar deltaT = mesh().time().deltaTValue();
    const label nNodes = quadrature_.nodes().size();

    List<scalarField> Cps(nNodes);

    forAll(Cps, nodei)
    {
        Cps[nodei] = Cp(nodei)().primitiveField();
    }

    forAll(Q, celli)
    {
        if (Q[celli] == 0)
        {
            continue;
        }

        scalar mass = 0;

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            const volVelocityNode& node = quadrature_.nodes()[nodei];

            mass +=
                Foam::max(node.weight()[celli], scalar(0))
               *Foam::max(node.abscissae()[sizeIndex_][celli], scalar(0));
        }

        if (mass <= VSMALL)
        {
            QLeft[celli] = Q[celli];
            continue;
        }

        // The enthalpy per unit mass the heat gives the nodes together; a
        // node takes it up to Cp_i (Tmax - T_i), which brings it to Tmax,
        // and a heat taken from the nodes (a vapour hotter than the wall)
        // takes from a node no more than brings it down to Tmax. What the
        // nodes do not take is summed from their shortfalls, so that it is
        // zero exactly where none is capped
        const scalar dh = Q[celli]*deltaT/mass;
        scalar left = 0;

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            volVelocityNode& node = quadrature_.nodes()[nodei];

            if (node.weight()[celli] <= 0)
            {
                continue;
            }

            const scalar toWall =
                Cps[nodei][celli]*(Tmax[celli] - Ts_[nodei][celli]);

            const scalar dhi =
                dh > 0
              ? Foam::min(dh, Foam::max(toWall, scalar(0)))
              : Foam::max(dh, Foam::min(toWall, scalar(0)));

            node.abscissae()[enthalpyIndex_][celli] += dhi;

            left +=
                node.weight()[celli]
               *Foam::max(node.abscissae()[sizeIndex_][celli], scalar(0))
               *(dh - dhi);
        }

        QLeft[celli] = left/deltaT;
    }

    correct();

    return tQLeft;
}


Foam::tmp<Foam::volScalarField> Foam::dispersedPhase::exchangeHeat
(
    const PtrList<volScalarField>& shares,
    const volScalarField& Tc
)
{
    const fvMesh& mesh = this->mesh();
    const scalar deltaT = mesh.time().deltaTValue();
    const volScalarField& p = thermo_->p();
    const labelList cells(identity(mesh.nCells()));

    tmp<volScalarField> tQ
    (
        volScalarField::New
        (
            IOobject::groupName("Qdot", name_),
            mesh,
            dimensionedScalar(dimPower/dimVolume, 0)
        )
    );

    if (!energy())
    {
        return tQ;
    }

    scalarField& Q = tQ.ref().primitiveFieldRef();

    forAll(quadrature_.nodes(), nodei)
    {
        volVelocityNode& node = quadrature_.nodes()[nodei];

        const scalarField& w = node.weight().primitiveField();
        const scalarField& m = node.abscissae()[sizeIndex_].primitiveField();
        scalarField& h = node.abscissae()[enthalpyIndex_].primitiveFieldRef();

        const scalarField& share = shares[nodei].primitiveField();

        // The enthalpy of the node at the temperature of the phase around it,
        // of its own composition
        scalarField hc;

        if (composition_)
        {
            hc.setSize(h.size());
            scalarField Y;

            forAll(hc, celli)
            {
                nodeComposition(nodei, celli, -1, Y);
                hc[celli] = mixtureHs(Y, p[celli], Tc[celli]);
            }
        }
        else
        {
            hc = thermo_->he(p.primitiveField(), Tc.primitiveField(), cells);
        }

        forAll(h, celli)
        {
            // A node that carries nothing or exchanges nothing has no share
            if (share[celli] <= 0)
            {
                continue;
            }

            const scalar mass =
                Foam::max(w[celli], scalar(0))*Foam::max(m[celli], scalar(0));

            const scalar dh = (hc[celli] - h[celli])*share[celli];

            h[celli] += dh;
            Q[celli] += mass*dh/deltaT;
        }
    }

    quadrature_.updateMoments();
    nodesAhead_ = false;

    correct();

    return tQ;
}


Foam::scalar Foam::dispersedPhase::Sc(const word& species) const
{
    if (!Sc_.found(species))
    {
        FatalIOErrorInFunction(dict_)
            << "The Schmidt number of " << species << " in the gas of phase "
            << name_ << " is needed, for its diffusivity on the side of the "
            << "gas: give it in the sub-dictionary Sc of the phase." << nl
            << exit(FatalIOError);
    }

    const scalar Sc = Sc_.get<scalar>(species);

    if (Sc <= 0)
    {
        FatalIOErrorInFunction(dict_)
            << "The Schmidt number of " << species << " in the gas of phase "
            << name_ << " has to be positive, not " << Sc << "." << nl
            << exit(FatalIOError);
    }

    return Sc;
}


void Foam::dispersedPhase::reportMaxD
(
    labelList& nAboveMaxD,
    scalarList& dAboveMaxD
)
{
    Pstream::listCombineReduce(nAboveMaxD, plusEqOp<label>());
    Pstream::listCombineReduce(dAboveMaxD, maxEqOp<scalar>());

    const label timeIndex = this->mesh().time().timeIndex();

    if (sum(nAboveMaxD) == 0 || timeIndex == maxDReportIndex_)
    {
        return;
    }

    maxDReportIndex_ = timeIndex;

    if (!maxDWarned_)
    {
        maxDWarned_ = true;

        WarningInFunction
            << "Nodes of phase " << name_ << " carry bubbles larger than "
            << "maxD = " << maxD_.value() << " m: their forces take maxD. "
            << "Raise maxD of the phase above the diameters reported at "
            << "every step." << endl;
    }

    // Every node with bubbles larger than maxD where it is present: the
    // cells that hold them and their largest diameter
    Info<< name_ << ": maxD = " << maxD_.value() << " m";

    forAll(nAboveMaxD, nodei)
    {
        if (nAboveMaxD[nodei])
        {
            Info<< "; node " << nodei << " above maxD cells = "
                << nAboveMaxD[nodei] << ", d max = " << dAboveMaxD[nodei]
                << " m";
        }
    }

    Info<< endl;
}


void Foam::dispersedPhase::correct()
{
    volScalarField& alpha = *this;

    alpha = dimensionedScalar(dimless, 0);
    d_ = dimensionedScalar(dimLength, 0);
    U_ = dimensionedVector(dimVelocity, Zero);

    const label nNodes = quadrature_.nodes().size();
    labelList nAboveMaxD(nNodes, 0);
    scalarList dAboveMaxD(nNodes, 0);

    // The temperatures and the densities of the nodes, which their volumes
    // follow, from their enthalpies
    if (energy())
    {
        correctNodeThermo();
    }

    forAll(quadrature_.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature_.nodes()[nodei];
        const volScalarField& size = node.abscissae()[sizeIndex_];

        alphas_[nodei] = nodeAlpha(nodei);

        const tmp<volScalarField> tdSize(bubbleDiameter(size, rho(nodei)));
        const scalarField& dSize = tdSize().primitiveField();

        // The cells where the node carries bubbles larger than maxD, which
        // the forces see at maxD (the kernels take the diameter of the
        // node's mass and density, quadratureNode::setDensity)
        forAll(dSize, celli)
        {
            if
            (
                dSize[celli] > maxD_.value()
             && alphas_[nodei][celli] > residualAlpha_.value()
            )
            {
                nAboveMaxD[nodei]++;
                dAboveMaxD[nodei] =
                    Foam::max(dAboveMaxD[nodei], dSize[celli]);
            }
        }

        ds_[nodei] = Foam::min(Foam::max(tdSize, minD_), maxD_);

        alpha += alphas_[nodei];
        d_ += alphas_[nodei]*ds_[nodei];
        U_ += alphas_[nodei]*node.velocityAbscissae();
    }

    // Means over the nodes weighted by their volume fractions: a convex
    // combination of the values of the nodes where the fraction of the
    // phase is above VSMALL, and zero where there is none
    const dimensionedScalar tiny(dimless, VSMALL);

    d_ /= Foam::max(alpha, tiny);
    U_ /= Foam::max(alpha, tiny);

    reportMaxD(nAboveMaxD, dAboveMaxD);

    if (energy())
    {
        correctPhaseThermo();
    }

    phi_ = fvc::flux(U_);

    // The fluxes of the phase are those of the nodes the scheme carried,
    // set when the fluxes were; before any transport they are those of the
    // mean velocity
    if (!transport_.momentAdvection().hasNodeFluxes())
    {
        alphaPhi_ = fvc::interpolate(alpha)*phi_;
        alphaRhoPhi_ = fvc::interpolate(thermo_->rho())*alphaPhi_;
    }
}


void Foam::dispersedPhase::refreshBoundaryNodes()
{
    // The nodes of a patch are those of the last inversion of its moments,
    // made after their conditions were evaluated. The exchanges of the step
    // change the nodes of the cells and rebuild the moments from them, the
    // boundary ones as they were, so a patch whose moments follow the cells
    // would keep the state before the exchanges: the boundary moments are
    // evaluated again and inverted, and the fields of the phase follow
    forAll(quadrature_.moments(), mi)
    {
        quadrature_.moments()[mi].correctBoundaryConditions();
    }

    quadrature_.updateBoundaryQuadrature();

    correct();
}


// ************************************************************************* //
