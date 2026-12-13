/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2026 Alberto Passalacqua
    Copyright (C) 2018 OpenFOAM Foundation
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

#include "alphaAndDiameter.H"
#include "rhoReactionThermo.H"
#include "constants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{
    defineTypeNameAndDebug(alphaAndDiameter, 0);

    addToRunTimeSelectionTable
    (
        momentGenerationModel,
        alphaAndDiameter,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

Foam::autoPtr<Foam::rhoThermo>
Foam::momentGenerationSubModels::alphaAndDiameter::newThermo
(
    const fvMesh& mesh,
    const word& phaseName
)
{
    // A thermo with species is a rhoReactionThermo, which the selection
    // table of rhoThermo does not hold: the mixture of the thermo says which
    // of the two to select
    const IOdictionary thermoDict
    (
        IOobject
        (
            IOobject::groupName(basicThermo::dictName, phaseName),
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    const word mixture
    (
        thermoDict.subDict("thermoType").get<word>("mixture")
    );

    if (mixture != "pureMixture")
    {
        return autoPtr<rhoThermo>(rhoReactionThermo::New(mesh, phaseName).ptr());
    }

    return rhoThermo::New(mesh, phaseName);
}


// * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * * //

namespace
{

//- Number density of the spheres of diameter d that hold the volume
//  fraction alpha; zero where the diameter is
Foam::scalarField numberDensity
(
    const Foam::scalarField& alpha,
    const Foam::scalarField& d
)
{
    Foam::scalarField n(alpha.size(), Foam::Zero);

    forAll(n, i)
    {
        if (d[i] > 0)
        {
            n[i] =
                alpha[i]
               /(Foam::constant::mathematical::pi/6.0*Foam::pow3(d[i]));
        }
    }

    return n;
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::momentGenerationSubModels::alphaAndDiameter::alphaAndDiameter
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& phaseName,
    const labelListList& momentOrders,
    const label nNodes
)
:
    momentGenerationModel(mesh, dict, phaseName, momentOrders, nNodes),
    alpha_
    (
        IOobject
        (
            IOobject::groupName
            (
                "alpha",
                phaseName
            ),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 1.0)
    ),
    scale_(dict.lookupOrDefault("scale", false)),
    rho_
    (
        IOobject
        (
            IOobject::groupName
            (
                "rho",
                IOobject::group(dict.name())
            ),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("rho", dimDensity, 0.0)
    ),
    diameters_(nNodes),
    alphas_(nNodes),
    sumAlpha_(),
    massBased_(dict.lookupOrDefault("massBased", true))
{
    // The density makes the mass of a bubble; a size that is a length
    // needs none
    if (!massBased_)
    {
        return;
    }

    if (!dict.found("rho"))
    {
        autoPtr<rhoThermo> thermo = newThermo(mesh, alpha_.group());
        rho_ = thermo->rho();
    }
    else
    {
        rho_.primitiveFieldRef() = scalarField("rho", dict, mesh.nCells());

        // On the boundary the density of the cells next to it
        forAll(rho_.boundaryField(), patchi)
        {
            rho_.boundaryFieldRef()[patchi] ==
                rho_.boundaryField()[patchi].patchInternalField();
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::momentGenerationSubModels::alphaAndDiameter::~alphaAndDiameter()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::momentGenerationSubModels::alphaAndDiameter::setNodes
(
    const dictionary& dict,
    const label patchi
)
{
    label size = reset(patchi);
    sumAlpha_ = scalarField(size, Zero);
    forAll(weights_, nodei)
    {
        word nodeName = "node" + Foam::name(nodei);

        if(dict.found(nodeName))
        {
            dictionary nodeDict(dict.subDict(nodeName));
            diameters_[nodei] = scalarField("diameter", nodeDict, size);
            alphas_[nodei] = scalarField("alpha", nodeDict, size);
            sumAlpha_ += alphas_[nodei];
        }
        else
        {
            diameters_[nodei] = scalarField(size, Zero);
            alphas_[nodei] = scalarField(size, Zero);
        }
    }

    sumAlpha_ = max(sumAlpha_, SMALL);

    // Volume fraction and density on the cells or on the patch

    scalarField alpha, rho;
    if (patchi == -1)
    {
        alpha = alpha_.primitiveField();
        rho = rho_.primitiveField();
    }
    else
    {
        alpha = alpha_.boundaryField()[patchi];
        rho = rho_.boundaryField()[patchi];
    }

    forAll(weights_, nodei)
    {
        // Volume fraction of the node: its share of alpha, divided by the
        // sum of the shares where they are scaled
        scalarField alphai(alpha*alphas_[nodei]);

        if (scale_)
        {
            alphai /= sumAlpha_;
        }

        weights_[nodei] = numberDensity(alphai, diameters_[nodei]);

        if (massBased_)
        {
            abscissae_[nodei][0] =
                Foam::constant::mathematical::pi/6.0*rho*pow3(diameters_[nodei]);
        }
        else
        {
            abscissae_[nodei][0] = diameters_[nodei];
        }
    }

}


void Foam::momentGenerationSubModels::alphaAndDiameter::setNodes
(
    const dictionary& dict,
    const labelList& cells
)
{
    label size = reset(cells);
    sumAlpha_ = scalarField(size, Zero);
    
    forAll(weights_, nodei)
    {
        word nodeName = "node" + Foam::name(nodei);
        if(dict.found(nodeName))
        {
            dictionary nodeDict(dict.subDict(nodeName));
            diameters_[nodei] = scalarField("diameter", nodeDict, size);
            alphas_[nodei] = scalarField("alpha", nodeDict, size);
            sumAlpha_ += alphas_[nodei];
        }
        else
        {
            diameters_[nodei] = scalarField(size, Zero);
            alphas_[nodei] = scalarField(size, Zero);
        }
    }

    sumAlpha_ = max(sumAlpha_, SMALL);
    scalarField alpha(size, Zero);
    scalarField rho(size, Zero);
    
    forAll(cells, celli)
    {
        alpha[celli] = alpha_[cells[celli]];
        rho[celli] = rho_[cells[celli]];
    }

    forAll(weights_, nodei)
    {
        // Volume fraction of the node: its share of alpha, divided by the
        // sum of the shares where they are scaled
        scalarField alphai(alpha*alphas_[nodei]);

        if (scale_)
        {
            alphai /= sumAlpha_;
        }

        weights_[nodei] = numberDensity(alphai, diameters_[nodei]);

        if (massBased_)
        {
            abscissae_[nodei][0] =
                Foam::constant::mathematical::pi/6.0*rho*pow3(diameters_[nodei]);
        }
        else
        {
            abscissae_[nodei][0] = diameters_[nodei];
        }
    }

}


void Foam::momentGenerationSubModels::alphaAndDiameter::updateMoments
(
    const dictionary& dict,
    const label patchi
)
{
    setNodes(dict, patchi);

    momentGenerationModel::updateMoments();
}


void Foam::momentGenerationSubModels::alphaAndDiameter::updateMoments
(
    const dictionary& dict,
    const labelList& cells
)
{
    setNodes(dict, cells);

    momentGenerationModel::updateMoments();
}


// ************************************************************************* //
