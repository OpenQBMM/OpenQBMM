/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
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

#include "firstOrderKineticUnivariateAdvection.H"
#include "basicMultivariateFieldMomentInversion.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace univariateAdvection
{
    defineTypeNameAndDebug(firstOrderKinetic, 0);

    addToRunTimeSelectionTable
    (
        univariateMomentAdvection,
        firstOrderKinetic,
        dictionary
    );
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::univariateAdvection::firstOrderKinetic::firstOrderKinetic
(
    const dictionary& dict,
    const scalarQuadratureApproximation& quadrature,
    const surfaceScalarField& phi,
    const supportType& support
)
:
    univariateMomentAdvection(dict, quadrature, phi, support),
    nodes_(),
    nodesNei_(),
    nodesOwn_(),
    momentsNei_
    (
        name_,
        nMoments_,
        nodesNei_,
        nDimensions_,
        moments_.indexes(),
        nDimensions_ == 1
      ? List<supportType>(1, support)
      : moments_.supports()
    ),
    momentsOwn_
    (
        name_,
        nMoments_,
        nodesOwn_,
        nDimensions_,
        moments_.indexes(),
        nDimensions_ == 1
      ? List<supportType>(1, support)
      : moments_.supports()
    ),
    momentFieldInverter_()
{
    // A quadrature of more than one dimension is rebuilt on the faces with
    // all of its nodes
    if (nDimensions_ > 1)
    {
        nNodes_ = quadrature.nodeIndexes().size();
    }
    else if (nMoments_ % 2 == 0)
    {
        nNodes_ = nMoments_/2;
    }
    else
    {
        nNodes_ = (nMoments_ - 1)/2 + 1;
    }

    // The nodes of the face quadratures are the first nNodes_ of the
    // quadrature, with its node indexes
    if (nNodes_ > quadrature.nodeIndexes().size())
    {
        FatalErrorInFunction
            << "The face reconstruction needs " << nNodes_ << " nodes and "
            << "the quadrature " << quadrature.name() << " has "
            << quadrature.nodeIndexes().size() << "." << nl
            << exit(FatalError);
    }

    const labelListList nodeIndexes
    (
        SubList<labelList>(quadrature.nodeIndexes(), nNodes_)
    );

    nodes_ = autoPtr<mappedPtrList<volScalarNode>>
    (
        new mappedPtrList<volScalarNode>(nNodes_, nodeIndexes)
    );

    nodesNei_ = autoPtr<mappedPtrList<surfaceScalarNode>>
    (
        new mappedPtrList<surfaceScalarNode>(nNodes_, nodeIndexes)
    );

    nodesOwn_ = autoPtr<mappedPtrList<surfaceScalarNode>>
    (
        new mappedPtrList<surfaceScalarNode>(nNodes_, nodeIndexes)
    );

    mappedPtrList<volScalarNode>& nodes = nodes_();
    mappedPtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    mappedPtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();

    PtrList<dimensionSet> abscissaDimensions(nDimensions_);

    forAll(abscissaDimensions, dimi)
    {
        abscissaDimensions.set
        (
            dimi,
            new dimensionSet(moments_.abscissaDimensions(dimi))
        );
    }

    // Populating nodes and interpolated nodes
    forAll(nodes, nodei)
    {
        nodes.set
        (
            nodei,
            new volScalarNode
            (
                "nodeAdvection" + Foam::name(nodei),
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions
            )
        );

        nodesNei.set
        (
            nodei,
            new surfaceScalarNode
            (
                "nodeRadau" + Foam::name(nodei) + "Nei",
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions
            )
        );

        nodesOwn.set
        (
            nodei,
            new surfaceScalarNode
            (
                "nodeRadau" + Foam::name(nodei) + "Own",
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions
            )
        );
    }

    // Setting face values of moments, by position in the set
    forAll(momentsNei_, momenti)
    {
        momentsNei_.set
        (
            momenti,
            new surfaceScalarMoment
            (
                name_,
                moments_[momenti].cmptOrders(),
                nodesNei_,
                fvc::interpolate(moments_[momenti]),
                "Nei"
            )
        );

        momentsOwn_.set
        (
            momenti,
            new surfaceScalarMoment
            (
                name_,
                moments_[momenti].cmptOrders(),
                nodesOwn_,
                fvc::interpolate(moments_[momenti]),
                "Own"
            )
        );
    }

    // The inverter reads the dictionary the scheme was selected from, not
    // the momentAdvection entry of the quadrature: they are the same in a
    // case, but not for a scheme built from another dictionary
    if (nDimensions_ == 1)
    {
        momentFieldInverter_.reset
        (
            new basicFieldMomentInversion
            (
                dict,
                moments_[0].mesh(),
                quadrature.momentOrders(),
                quadrature.nodeIndexes(),
                nodes_()[0].velocityIndexes()
            )
        );
    }
    else
    {
        // A quadrature of more than one dimension is inverted with the
        // multivariate inversion of that dictionary, or with that of the
        // quadrature where the scheme does not give one of its own
        const dictionary& inversionDict =
            (
                dict.found("basicMultivariateMomentInversion")
             || dict.found("basicVelocityMomentInversion")
            )
          ? dict
          : static_cast<const dictionary&>(quadrature);

        momentFieldInverter_.reset
        (
            new basicMultivariateFieldMomentInversion
            (
                inversionDict,
                moments_[0].mesh(),
                quadrature.momentOrders(),
                quadrature.nodeIndexes(),
                labelList(1, -1)
            )
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::univariateAdvection::firstOrderKinetic::~firstOrderKinetic()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::univariateAdvection::firstOrderKinetic::interpolateNodes()
{
    const PtrList<volScalarNode>& nodes = nodes_();
    PtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    PtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();

    // Upwinding the weights and the abscissae is what makes the scheme
    // first order and realizable, so it is not read from the dictionary
    IStringStream weightOwnLimiter("upwind");
    IStringStream abscissaOwnLimiter("upwind");

    tmp<surfaceInterpolationScheme<scalar>> weightOwnScheme
    (
        fvc::scheme<scalar>(own_, weightOwnLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> abscissaOwnScheme
    (
        fvc::scheme<scalar>(own_, abscissaOwnLimiter)
    );

    IStringStream weightNeiLimiter("upwind");
    IStringStream abscissaNeiLimiter("upwind");

    tmp<surfaceInterpolationScheme<scalar>> weightNeiScheme
    (
        fvc::scheme<scalar>(nei_, weightNeiLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> abscissaNeiScheme
    (
        fvc::scheme<scalar>(nei_, abscissaNeiLimiter)
    );

    forAll(nodes, rNodei)
    {
        const volScalarNode& node(nodes[rNodei]);
        surfaceScalarNode& nodeNei(nodesNei[rNodei]);
        surfaceScalarNode& nodeOwn(nodesOwn[rNodei]);

        nodeOwn.weight() =
            weightOwnScheme().interpolate(node.weight());

        nodeNei.weight() =
            weightNeiScheme().interpolate(node.weight());

        forAll(node.abscissae(), cmpt)
        {
            nodeOwn.abscissae()[cmpt] =
                abscissaOwnScheme().interpolate
                (
                    node.abscissae()[cmpt]
                );

            nodeNei.abscissae()[cmpt] =
                abscissaNeiScheme().interpolate
                (
                    node.abscissae()[cmpt]
                );
        }
    }
}

Foam::scalar
Foam::univariateAdvection::firstOrderKinetic::realizableCo() const
{
    // Returning 1 because the restriction of this scheme is the same CFL
    // condition of the main scheme.
    return 1.0;
}

void Foam::univariateAdvection::firstOrderKinetic::update()
{
    momentFieldInverter_().invert(moments_, nodes_());
    interpolateNodes();
    momentsNei_.update();
    momentsOwn_.update();

    dimensionedScalar zeroPhi("zero", phi_.dimensions(), Zero);

    forAll(divMoments_, divi)
    {
        divMoments_[divi] =
            fvc::surfaceIntegrate
            (
                momentsNei_[divi]*min(phi_, zeroPhi)
              + momentsOwn_[divi]*max(phi_, zeroPhi)
            );
    }
}

// ************************************************************************* //
