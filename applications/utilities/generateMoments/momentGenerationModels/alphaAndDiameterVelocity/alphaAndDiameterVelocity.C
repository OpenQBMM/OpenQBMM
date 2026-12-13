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

#include "alphaAndDiameterVelocity.H"
#include "rhoReactionThermo.H"
#include "constants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{
    defineTypeNameAndDebug(alphaAndDiameterVelocity, 0);

    addToRunTimeSelectionTable
    (
        momentGenerationModel,
        alphaAndDiameterVelocity,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::momentGenerationSubModels::alphaAndDiameterVelocity::alphaAndDiameterVelocity
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& phaseName,
    const labelListList& momentOrders,
    const label nNodes
)
:
    alphaAndDiameter(mesh, dict, phaseName, momentOrders, nNodes),
    thermo_()
{
    // The coordinates of a node carrying its enthalpy: the size, the
    // enthalpy, the mass fractions of the species, if any, and three
    // velocity components
    if (momentOrders.size() && momentOrders[0].size() >= 5)
    {
        thermo_ = newThermo(mesh, alpha_.group());

        const label nSpecies = momentOrders[0].size() - 5;

        if (nSpecies > 0)
        {
            if (!isA<rhoReactionThermo>(thermo_()))
            {
                FatalIOErrorInFunction(dict)
                    << "The bubbles of phase " << alpha_.group() << " carry "
                    << "their composition, and the thermo of the phase has "
                    << "no species." << nl << exit(FatalIOError);
            }

            const label nThermoSpecies =
                refCast<rhoReactionThermo>(thermo_()).composition()
               .species().size();

            if (nSpecies != nThermoSpecies)
            {
                FatalIOErrorInFunction(dict)
                    << "The bubbles of phase " << alpha_.group() << " carry "
                    << nSpecies << " mass fractions, and the thermo of the "
                    << "phase has " << nThermoSpecies << " species." << nl
                    << exit(FatalIOError);
            }
        }

        if (thermo_->he().member() != "h")
        {
            FatalIOErrorInFunction(dict)
                << "The bubbles of phase " << alpha_.group() << " carry "
                << "their sensible enthalpy, and the thermo of the phase "
                << "carries " << thermo_->he().name() << "." << nl
                << "    Set energy sensibleEnthalpy in "
                << "constant/thermophysicalProperties." << alpha_.group()
                << "." << nl << exit(FatalIOError);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::momentGenerationSubModels::alphaAndDiameterVelocity::~alphaAndDiameterVelocity()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::momentGenerationSubModels::alphaAndDiameterVelocity::setVelocities
(
    const dictionary& dict,
    const label patchi,
    const labelList& cells
)
{
    // Number of values of the nodes: the size of the cells or patch they
    // were set on
    const label size = weights_[0].size();

    // The velocity components are the last three coordinates of a node; the
    // enthalpy, where the bubbles carry it, is the second, followed by the
    // mass fractions of the species
    const label nCmpts = abscissae_[0].size();
    const label firstVelocity = nCmpts - 3;
    const bool enthalpy = firstVelocity >= 2;
    const label nSpecies = Foam::max(firstVelocity - 2, label(0));

    if (firstVelocity < 1)
    {
        FatalErrorInFunction
            << "The nodes of phase " << IOobject::group(dict.name())
            << " have " << nCmpts << " coordinates: a size, three "
            << "velocity components, and the enthalpy and the composition "
            << "of the bubbles where they carry them." << nl
            << exit(FatalError);
    }

    const basicSpecieMixture* composition =
        nSpecies
      ? &refCast<rhoReactionThermo>(thermo_()).composition()
      : nullptr;

    // Pressure, temperature of the phase and cells at which the
    // thermophysical properties of a node are evaluated
    scalarField p;
    scalarField Tphase;
    labelList thermoCells;

    if (enthalpy)
    {
        const volScalarField& pField = thermo_->p();
        const volScalarField& TField = thermo_->T();

        if (patchi != -1)
        {
            p = pField.boundaryField()[patchi];
            Tphase = TField.boundaryField()[patchi];
            thermoCells = mesh_.boundary()[patchi].faceCells();
        }
        else if (cells.size())
        {
            p = scalarField(pField.primitiveField(), cells);
            Tphase = scalarField(TField.primitiveField(), cells);
            thermoCells = cells;
        }
        else
        {
            p = pField.primitiveField();
            Tphase = TField.primitiveField();
            thermoCells = identity(mesh_.nCells());
        }
    }

    forAll(weights_, nodei)
    {
        const word nodeName("node" + Foam::name(nodei));

        if (!dict.found(nodeName))
        {
            continue;
        }

        const dictionary& nodeDict = dict.subDict(nodeName);

        const vectorField U("U", nodeDict, size);

        for (label cmpt = firstVelocity; cmpt < nCmpts; cmpt++)
        {
            abscissae_[nodei][cmpt] = U.component(cmpt - firstVelocity);
        }

        if (!enthalpy)
        {
            continue;
        }

        // Composition of the node: the mass fraction of every species, in
        // the subdictionary Y, zero for a species it does not name
        List<scalarField> Y(nSpecies);

        if (nSpecies)
        {
            const dictionary& YDict = nodeDict.subDict("Y");
            scalarField sumY(size, Zero);

            forAll(Y, j)
            {
                const word& name = composition->species()[j];

                Y[j] =
                    YDict.found(name)
                  ? scalarField(name, YDict, size)
                  : scalarField(size, Zero);

                sumY += Y[j];

                abscissae_[nodei][2 + j] = Y[j];
            }

            if (gMax(mag(sumY - 1)) > 1e-6)
            {
                FatalIOErrorInFunction(YDict)
                    << "The mass fractions of node " << nodei << " sum to "
                    << gMin(sumY) << " to " << gMax(sumY) << ", not one."
                    << nl << exit(FatalIOError);
            }
        }

        // Sensible enthalpy, heat capacity and density of the composition of
        // the node at a point: mass-weighted sums of those of the species,
        // the density from their additive volumes
        auto mixture = [&](const label i, const scalar pi, const scalar Ti)
        {
            scalar hi = 0;
            scalar Cpi = 0;
            scalar vi = 0;

            forAll(Y, j)
            {
                hi += Y[j][i]*composition->Hs(j, pi, Ti);
                Cpi += Y[j][i]*composition->Cp(j, pi, Ti);

                if (Y[j][i] > 0)
                {
                    vi += Y[j][i]/composition->rho(j, pi, Ti);
                }
            }

            return Vector<scalar>(hi, Cpi, 1/vi);
        };

        // Enthalpy and temperature of the node, one from the other; the
        // temperature of a mixture of given enthalpy by Newton iterations
        // from that of the phase
        scalarField h;
        scalarField T;

        if (nSpecies && nodeDict.found("T"))
        {
            T = scalarField("T", nodeDict, size);
            h.setSize(size);

            forAll(h, i)
            {
                h[i] = mixture(i, p[i], T[i]).x();
            }
        }
        else if (nSpecies && nodeDict.found("h"))
        {
            h = scalarField("h", nodeDict, size);
            T = Tphase;

            forAll(T, i)
            {
                for (label iter = 0; iter < 100; iter++)
                {
                    const Vector<scalar> m(mixture(i, p[i], T[i]));
                    const scalar dT = (h[i] - m.x())/m.y();
                    T[i] += dT;

                    if (mag(dT) <= 1e-12*T[i])
                    {
                        break;
                    }
                }
            }
        }
        else if (nodeDict.found("T"))
        {
            T = scalarField("T", nodeDict, size);
            h = thermo_->he(p, T, thermoCells);
        }
        else if (nodeDict.found("h"))
        {
            h = scalarField("h", nodeDict, size);
            T = thermo_->THE(h, p, Tphase, thermoCells);
        }
        else
        {
            FatalIOErrorInFunction(nodeDict)
                << "The bubbles carry their enthalpy: give node " << nodei
                << " its temperature T or its sensible enthalpy h." << nl
                << exit(FatalIOError);
        }

        abscissae_[nodei][1] = h;

        // Mass of a bubble of the node at the density of its gas, which
        // leaves its volume fraction and number density as given
        if (massBased_)
        {
            scalarField rhoPhase;

            if (patchi != -1)
            {
                rhoPhase = rho_.boundaryField()[patchi];
            }
            else if (cells.size())
            {
                rhoPhase = scalarField(rho_.primitiveField(), cells);
            }
            else
            {
                rhoPhase = rho_.primitiveField();
            }

            scalarField rhoi(size);

            if (nSpecies)
            {
                forAll(rhoi, i)
                {
                    rhoi[i] = mixture(i, p[i], T[i]).z();
                }
            }
            else
            {
                rhoi = thermo_->rhoEoS(p, T, thermoCells);
            }

            forAll(rhoi, i)
            {
                if (rhoPhase[i] > 0)
                {
                    abscissae_[nodei][0][i] *= rhoi[i]/rhoPhase[i];
                }
            }
        }
    }
}


void Foam::momentGenerationSubModels::alphaAndDiameterVelocity::updateMoments
(
    const dictionary& dict,
    const label patchi
)
{
    // The velocities are set after the nodes, which zero every abscissa
    setNodes(dict, patchi);
    setVelocities(dict, patchi, labelList());

    momentGenerationModel::updateMoments();
}


void Foam::momentGenerationSubModels::alphaAndDiameterVelocity::updateMoments
(
    const dictionary& dict,
    const labelList& cells
)
{
    setNodes(dict, cells);
    setVelocities(dict, -1, cells);

    momentGenerationModel::updateMoments();
}

// ************************************************************************* //
