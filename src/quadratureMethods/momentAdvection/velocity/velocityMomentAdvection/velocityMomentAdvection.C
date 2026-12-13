/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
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

#include "velocityMomentAdvection.H"
#include "IOmanip.H"
#include "wallFvPatch.H"
#include "symmetryFvPatch.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(velocityMomentAdvection, 0);
    defineRunTimeSelectionTable(velocityMomentAdvection, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::velocityMomentAdvection::velocityMomentAdvection
(
    const dictionary& dict,
    const velocityQuadratureApproximation& quadrature,
    const List<supportType>& supports
)
:
    name_(quadrature.name()),
    moments_(quadrature.moments()),
    nodes_(quadrature.nodes()),
    nodesNei_(),
    nodesOwn_(),
    nMoments_(moments_.size()),
    own_
    (
        IOobject
        (
            "velocityMomentAdvection:own",
            moments_(0).mesh().time().timeName(),
            moments_(0).mesh()
        ),
        moments_(0).mesh(),
        dimensionedScalar("own", dimless, 1.0)
    ),
    nei_
    (
        IOobject
        (
            "velocityMomentAdvection:nei",
            moments_(0).mesh().time().timeName(),
            moments_(0).mesh()
        ),
        moments_(0).mesh(),
        dimensionedScalar("nei", dimless, -1.0)
    ),
    supports_(supports),
    momentOrders_(quadrature.momentOrders()),
    nodeIndexes_(quadrature.nodeIndexes()),
    divMoments_(nMoments_),
    momentFluxes_(nMoments_),
    boundaries_(moments_[0].boundaryField().size())
{
    forAll(divMoments_, momenti)
    {
        const labelList& momentOrder = momentOrders_[momenti];

        divMoments_.set
        (
            momenti,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "divMoment"
                       + mappedList<vector>::listToWord(momentOrder),
                        name_
                    ),
                    moments_(0).mesh().time().timeName(),
                    moments_(0).mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                moments_(0).mesh(),
                dimensionedScalar
                (
                    "zero", moments_[momenti].dimensions()/dimTime, 0
                )
            )
        );

        momentFluxes_.set
        (
            momenti,
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "momentFlux"
                       + mappedList<vector>::listToWord(momentOrder),
                        name_
                    ),
                    moments_(0).mesh().time().timeName(),
                    moments_(0).mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                moments_(0).mesh(),
                dimensionedScalar
                (
                    "zero",
                    moments_[momenti].dimensions()*dimVolume/dimTime,
                    0
                )
            )
        );
    }

    PtrList<dimensionSet> abscissaeDimensions(momentOrders_[0].size());

    forAll(abscissaeDimensions, dimi)
    {
        abscissaeDimensions.set
        (
            dimi,
            new dimensionSet(moments_.abscissaDimensions(dimi))
        );
    }

    nodesNei_ = autoPtr<PtrList<surfaceVelocityNode> >
    (
        new PtrList<surfaceVelocityNode>(nodes_.size())
    );

    nodesOwn_ = autoPtr<PtrList<surfaceVelocityNode> >
    (
        new PtrList<surfaceVelocityNode>(nodes_.size())
    );

    PtrList<surfaceVelocityNode>& nodesNei = nodesNei_();
    PtrList<surfaceVelocityNode>& nodesOwn = nodesOwn_();

    // Populating nodes and interpolated nodes
    forAll(nodes_, nodei)
    {
        const labelList& nodeIndex = nodeIndexes_[nodei];

        nodesNei.set
        (
            nodei,
            new surfaceVelocityNode
            (
                "nodeNei" + mappedList<scalar>::listToWord(nodeIndex),
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaeDimensions
            )
        );

        nodesOwn.set
        (
            nodei,
            new surfaceVelocityNode
            (
                "nodeOwn" + mappedList<scalar>::listToWord(nodeIndex),
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaeDimensions
            )
        );
    }

    const fvBoundaryMesh& bMesh = moments_[0].mesh().boundary();

    forAll(boundaries_, patchi)
    {
        boundaries_.set
        (
            patchi,
            fvQuadraturePatch::New
            (
                bMesh[patchi],
                dict.optionalSubDict(bMesh[patchi].name()),
                quadrature,
                nodesOwn_(),
                nodesNei_()
            ).ptr()
        );
    }

    // A sub-dictionary is matched to a patch by name, and a patch without
    // one is given a calculated condition, which does nothing: a name that
    // belongs to no patch, as a misspelled one, is reported
    wordList patchNames(bMesh.size());

    forAll(bMesh, patchi)
    {
        patchNames[patchi] = bMesh[patchi].name();
    }

    wordList unusedSubDicts;

    forAllConstIters(dict, iter)
    {
        if (!iter().isDict())
        {
            continue;
        }

        const word& entryName = iter().keyword();

        if (!patchNames.found(entryName))
        {
            unusedSubDicts.append(entryName);
        }
    }

    if (!unusedSubDicts.empty())
    {
        WarningInFunction
            << "The moment advection dictionary of " << name_
            << " carries sub-dictionaries that name no patch of the mesh:"
            << nl << "    " << unusedSubDicts << nl
            << "They are ignored. The patches of the mesh are:" << nl
            << "    " << patchNames << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::velocityMomentAdvection::~velocityMomentAdvection()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::velocityMomentAdvection::updateBoundaryConditions()
{
    forAll(boundaries_, patchi)
    {
        boundaries_[patchi].update();
    }
}

void Foam::velocityMomentAdvection::prepareNodeFluxes()
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityMomentAdvection::presenceShare(const label) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);

    return nullptr;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityMomentAdvection::faceValue
(
    const label,
    const PtrList<volScalarField>&,
    const surfaceScalarField&
) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);

    return nullptr;
}


void Foam::velocityMomentAdvection::setNodeFaceFluxes
(
    const PtrList<surfaceScalarField>&
)
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


void Foam::velocityMomentAdvection::setNodeFaceFluxes
(
    const PtrList<surfaceScalarField>&,
    const PtrList<surfaceScalarField>&
)
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


void Foam::velocityMomentAdvection::sideFluxes
(
    const label,
    const volVectorField&,
    surfaceScalarField&,
    surfaceScalarField&
) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


void Foam::velocityMomentAdvection::countedFractions
(
    const label,
    const PtrList<volScalarField>&,
    surfaceScalarField&,
    surfaceScalarField&
) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


void Foam::velocityMomentAdvection::limitNodeFluxes
(
    const PtrList<volScalarField>&,
    const volScalarField&
)
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


const Foam::surfaceScalarField&
Foam::velocityMomentAdvection::relinquishedFlux() const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);

    return nodes_[0].weight().mesh().magSf();
}


void Foam::velocityMomentAdvection::updateWithNodeFluxes()
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);
}


const Foam::surfaceScalarField& Foam::velocityMomentAdvection::phiOwn
(
    const label
) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);

    return nodes_[0].weight().mesh().magSf();
}


const Foam::surfaceScalarField& Foam::velocityMomentAdvection::phiNei
(
    const label
) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);

    return nodes_[0].weight().mesh().magSf();
}


Foam::tmp<Foam::surfaceScalarField> Foam::velocityMomentAdvection::flux
(
    const label,
    const volScalarField&
) const
{
    FatalErrorInFunction
        << "The advection scheme " << type() << " of " << name_
        << " does not keep the flux of every node: only a kinetic scheme "
        << "does." << nl << exit(FatalError);

    return nullptr;
}


// ************************************************************************* //
