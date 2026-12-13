/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    computeMoments

Description
    Computes moments of new orders from the quadrature of the moments of a
    case.

    For each quadrature listed in system/computeMomentsDict, the moments of
    constant/quadratureProperties.\<name\> are read at the latest time, or
    at the one closest to -time, and inverted, in the cells and on the
    boundaries, and the moments of the orders the dictionary lists are
    computed from the nodes and written as moment.\<orders\>.\<name\>,
    \f[
        M_{k_1 \ldots k_n} = \sum_i w_i \prod_j \xi_{ij}^{k_j}.
    \f]
    A univariate quadrature (basicFieldMomentInversion) is a scalar
    quadrature; a multivariate one (basicMultivariateFieldMomentInversion)
    is a quadrature of velocities, of a size and velocities, or of scalars
    conditioned on a primary one. An order of the moment set of the
    quadrature is not computed again.

    The support of a univariate quadrature is the model's, not the
    dictionary's: it is RPlus, that of a size, unless the entry supports
    gives another, (ZeroOne) for a mixture fraction. The supports of a
    multivariate quadrature are those its inversion sets, R for a velocity
    and RPlus for the size of sizeCHyQMOM and monoKinetic, and, for
    conditionalMeans, the model's, given by supports (R by default). The
    entry supports lists one support per coordinate, and one of another
    length is refused.

Usage
    \b computeMoments [OPTION]

    Options:
      - \par -time \<time\>
        The time whose moments are used, the latest by default.

    system/computeMomentsDict:
    \verbatim
    phases (populationBalance);

    populationBalance
    {
        moments ((6) (7) (10));

        // Optional, RPlus by default for a univariate quadrature
        supports (RPlus);
    }
    \endverbatim

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "calculatedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- A quadrature approximation that gives the moments computed from its
//  nodes the pointer it owns them by, without a second owner
template<class momentType, class nodeType>
class computeMomentsQuadrature
:
    public quadratureApproximation<momentType, nodeType>
{
public:

    //- Construct from the name of the quadrature, the mesh and the
    //  supports of the model
    computeMomentsQuadrature
    (
        const word& name,
        const fvMesh& mesh,
        const List<supportType>& supports
    )
    :
        quadratureApproximation<momentType, nodeType>(name, mesh, supports)
    {}

    //- The pointer to the nodes, which the quadrature owns
    const autoPtr<mappedPtrList<nodeType>>& nodesPtr() const
    {
        return this->nodes_;
    }
};

} // End namespace Foam


using namespace Foam;

//- The supports of the model of a quadrature of nCoordinates coordinates:
//  the entry supports of its dictionary, one per coordinate, or the default
List<supportType> readSupports
(
    const dictionary& dict,
    const label nCoordinates,
    const supportType defaultSupport
)
{
    if (!dict.found("supports"))
    {
        return List<supportType>(nCoordinates, defaultSupport);
    }

    const wordList names(dict.get<wordList>("supports"));

    if (names.size() != nCoordinates)
    {
        FatalIOErrorInFunction(dict)
            << "The entry supports " << flatOutput(names)
            << " needs one support per coordinate of the quadrature, "
            << nCoordinates << ", and has " << names.size() << "."
            << exit(FatalIOError);
    }

    return wordListToSupportTypeList(names);
}


//- Invert the moments of a quadrature and write the moments of the new
//  orders computed from its nodes
template<class momentType, class nodeType>
void computeMoments
(
    const word& name,
    const dictionary& dict,
    const List<supportType>& supports,
    const fvMesh& mesh
)
{
    computeMomentsQuadrature<momentType, nodeType> quadrature
    (
        name,
        mesh,
        supports
    );

    // Those of the moment set, which the closure may set itself
    Info<< "supports = "
        << flatOutput
           (
               supportTypeListToWordList(quadrature.moments().supports())
           )
        << endl;

    quadrature.updateBoundaryQuadrature();

    const nodeType& node0 = quadrature.nodes()[0];
    const label nDimensions = quadrature.momentOrders()[0].size();

    // The dimensions of each coordinate, a scalar abscissa or a component
    // of the velocity
    PtrList<dimensionSet> abscissaeDimensions(nDimensions);

    forAll(node0.scalarIndexes(), cmpt)
    {
        abscissaeDimensions.set
        (
            node0.scalarIndexes()[cmpt],
            new dimensionSet(node0.abscissae()[cmpt].dimensions())
        );
    }

    forAll(node0.velocityIndexes(), cmpt)
    {
        const label dimi = node0.velocityIndexes()[cmpt];

        if (dimi >= 0)
        {
            abscissaeDimensions.set(dimi, new dimensionSet(dimVelocity));
        }
    }

    // A moment computed from the nodes is calculated on every patch that
    // does not constrain it
    wordList patchTypes(mesh.boundary().size());

    forAll(patchTypes, patchi)
    {
        const word& patchType = mesh.boundary()[patchi].type();

        patchTypes[patchi] =
            polyPatch::constraintType(patchType)
          ? patchType
          : calculatedFvPatchScalarField::typeName;
    }

    const labelListList newMomentOrders(dict.lookup("moments"));

    forAll(newMomentOrders, mi)
    {
        const labelList& orders = newMomentOrders[mi];

        if (orders.size() != nDimensions)
        {
            FatalIOErrorInFunction(dict)
                << "The moment of orders " << orders << " has "
                << orders.size() << " orders, the quadrature " << name
                << " has " << nDimensions << " dimensions."
                << exit(FatalIOError);
        }

        if (quadrature.moments().found(orders))
        {
            WarningInFunction
                << "The moment of orders " << orders << " belongs to the "
                << "moment set of " << name << " and is not computed."
                << endl;

            continue;
        }

        dimensionSet momentDimensions(node0.weight().dimensions());

        forAll(orders, dimi)
        {
            momentDimensions *= pow(abscissaeDimensions[dimi], orders[dimi]);
        }

        momentType moment
        (
            name,
            orders,
            quadrature.nodesPtr(),
            volScalarField
            (
                IOobject
                (
                    "moment",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh,
                dimensionedScalar("moment", momentDimensions, Zero),
                patchTypes
            )
        );

        moment.update();
        moment.updateBoundaries();

        Info<< "Writing " << moment.name() << endl;

        moment.write();
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Computes moments of new orders from the quadrature of the moments of "
        "a case."
    );

    #include "addTimeOptions.H"
    #include "setRootCase.H"
    #include "createTime.H"

    // List of times
    instantList Times = runTime.times();

    // Default to latest time
    label startTime = Times.size() - 1;

    if (args.found("time"))
    {
        Foam::scalar timeValue = args.get<scalar>("time");
        startTime = Foam::Time::findClosestTimeIndex(Times, timeValue);
    }

    runTime.setTime(Times[startTime], startTime);

    #include "createMesh.H"

    IOdictionary computeMomentsDict
    (
        IOobject
        (
            "computeMomentsDict",
            mesh.time().system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const wordList phaseNames(computeMomentsDict.lookup("phases"));

    for (const word& phaseName : phaseNames)
    {
        const dictionary& dict = computeMomentsDict.subDict(phaseName);

        // The type of the quadrature is that of its field inversion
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

        const word fieldInversion
        (
            fieldMomentInversion::fieldInversionType(quadratureDict)
        );

        Info<< nl << "Quadrature " << phaseName << ": " << fieldInversion
            << endl;

        if (fieldInversion == "basicFieldMomentInversion")
        {
            const List<supportType> supports
            (
                readSupports(dict, 1, supportType::RPlus)
            );

            computeMoments<volScalarMoment, volScalarNode>
            (
                phaseName,
                dict,
                supports,
                mesh
            );
        }
        else
        {
            labelListList momentOrders;
            labelListList nodeIndexes;

            fieldMomentInversion::momentSet
            (
                quadratureDict,
                momentOrders,
                nodeIndexes
            );

            const List<supportType> supports
            (
                readSupports(dict, momentOrders[0].size(), supportType::R)
            );

            computeMoments<volVelocityMoment, volVelocityNode>
            (
                phaseName,
                dict,
                supports,
                mesh
            );
        }
    }

    Info<< nl << "End\n" << endl;

    return 0;
}

// ************************************************************************* //
