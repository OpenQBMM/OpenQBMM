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
    generateMoments

Description
    Generates the initial moment fields of a case from the parameters of the
    distribution given in system/generateMomentsDict.

    For each phase listed in the dictionary, the moment set is that of the
    inversion selected in constant/quadratureProperties.\<phase\>. A
    momentGenerationModel computes the moments from the entries of the
    internal field, of each patch of fixed value and of the regions selected
    by topoSet sources, as setFields does. The boundary conditions are read
    from the moment\<orders\>Boundary subdictionary of the phase or from the
    common boundaries subdictionary. The moments are written to time 0.

    With -singleCell the moments are generated on the mesh of one cell the
    single-cell solvers, mixingFoam among them, build for themselves, so
    that such a case needs no mesh of its own: its one patch is boundary,
    of type empty.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "hexCellFvMesh.H"
#include "fieldMomentInversion.H"
#include "momentGenerationModel.H"
#include "mappedPtrList.H"
#include "topoSetSource.H"
#include "cellSet.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Utility to generate moments to initialize QBMM solvers."
    );

    argList::addBoolOption
    (
        "singleCell",
        "Generate the moments on the mesh of one cell of the single-cell "
        "solvers"
    );

    #include "setRootCase.H"
    #include "createTime.H"

    autoPtr<fvMesh> meshPtr;

    if (args.found("singleCell"))
    {
        Info<< "Constructing single cell mesh" << nl << endl;

        meshPtr.reset
        (
            new simplifiedMeshes::hexCellFvMesh(runTime)
        );
    }
    else
    {
        Info<< "Create mesh for time = " << runTime.timeName() << nl << endl;

        meshPtr.reset
        (
            new fvMesh
            (
                IOobject
                (
                    polyMesh::defaultRegion,
                    runTime.timeName(),
                    runTime,
                    IOobject::MUST_READ
                )
            )
        );
    }

    fvMesh& mesh = meshPtr();

    Info<< "Reading initial conditions and creating moments" << nl << endl;

    IOdictionary phaseDicts
    (
        IOobject
        (
            "generateMomentsDict",
            mesh.time().system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    List<word> phases(phaseDicts.lookup("phases"));

    for (label phasei = 0; phasei < phases.size(); phasei++)
    {
        word phaseName = phases[phasei];
        const dictionary& phaseDict(phaseDicts.subDict(phaseName));

        Info<< "Creating moments for phase: " << phaseName << endl;

        // Quadrature properties of the phase
        IOdictionary quadratureDict
        (
            IOobject
            (
                IOobject::groupName
                (
                    "quadratureProperties",
                    phaseName
                ),
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        // Moment orders and node indexes of the inversion the case selects
        labelListList momentOrders;
        labelListList nodeIndexes;

        fieldMomentInversion::momentSet
        (
            quadratureDict,
            momentOrders,
            nodeIndexes
        );
        label nMoments = momentOrders.size();
        label nNodes = nodeIndexes.size();

        autoPtr<momentGenerationModel> momentGenerator =
            momentGenerationModel::New
            (
                mesh,
                phaseDict,
                phaseName,
                momentOrders,
                nNodes
            );

        mappedPtrList<dictionary> boundaries(nMoments, momentOrders);

        forAll(momentOrders, mi)
        {
            word bName =
                "moment"
              + mappedScalarList::listToWord(momentOrders[mi])
              + "Boundary";

            boundaries.set
            (
                momentOrders[mi],
                new dictionary
                (
                    phaseDict.found(bName)
                  ? phaseDict.subDict(bName)
                  : phaseDicts.subDict("boundaries")
                )
            );
        }


        mappedPtrList<volScalarField> moments(nMoments, momentOrders);

        // Internal field of the moments
        {
            Info<< "Setting internal fields" << nl << endl;

            const dictionary& dict
            (
                phaseDict.found("internal")
              ? phaseDict.subDict("internal")
              : phaseDict.subDict("default")
            );

            momentGenerator().updateMoments(dict);

            forAll(moments, mi)
            {
                const labelList& momentOrder = momentOrders[mi];

                moments.set
                (
                    momentOrder,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName
                            (
                                "moment",
                                IOobject::groupName
                                (
                                    mappedPtrList<scalar>::listToWord(momentOrder),
                                    phases[phasei]
                                )
                            ),
                            runTime.timeName(),
                            mesh,
                            IOobject::NO_READ,
                            IOobject::AUTO_WRITE
                        ),
                        mesh,
                        dimensionedScalar
                        (
                            "moment",
                            momentGenerator().momentDims()(momentOrder),
                            0.0
                        )
                    )
                );

                moments[mi].primitiveFieldRef() =
                    momentGenerator().moments()(momentOrder);

                // Boundary conditions from the boundary dictionary; the
                // values of the fixed-value patches are then replaced by the
                // moments of the distribution given for the patch
                moments(momentOrder).boundaryFieldRef().readField
                (
                    moments(momentOrder).internalField(),
                    boundaries[mi]
                );
            }
        }

        forAll(mesh.boundaryMesh(), bi)
        {
            if
            (
                moments[0].boundaryField()[bi].fixesValue()
             && (
                    phaseDict.found(mesh.boundaryMesh()[bi].name())
                 || phaseDict.found("default")
                )
            )
            {
                Info<< "Setting " << mesh.boundaryMesh()[bi].name()
                    << " boundary" << endl;

                const dictionary& dict
                (
                    phaseDict.found(mesh.boundaryMesh()[bi].name())
                  ? phaseDict.subDict(mesh.boundaryMesh()[bi].name())
                  : phaseDict.subDict("default")
                );

                momentGenerator().updateMoments(dict, bi);

                forAll(moments, mi)
                {
                    moments[mi].boundaryFieldRef()[bi] ==
                        momentGenerator().moments()[mi];
                }
            }
        }

        // Regions of the domain, selected by topoSet sources as in setFields
        if (phaseDict.found("regions"))
        {
            PtrList<entry> regions(phaseDict.lookup("regions"));

            forAll(regions, regionI)
            {
                const entry& region = regions[regionI];

                autoPtr<topoSetSource> source =
                    topoSetSource::New(region.keyword(), mesh, region.dict());

                if (source().setType() == topoSetSource::CELLSETSOURCE)
                {
                    cellSet selectedCellSet
                    (
                        mesh,
                        "cellSet",
                        mesh.nCells()/10+1  // Reasonable size estimate.
                    );

                    source->applyToSet
                    (
                        topoSetSource::NEW,
                        selectedCellSet
                    );

                    const labelList& cells = selectedCellSet.toc();
                    momentGenerator().updateMoments(region.dict(), cells);

                    forAll(cells, celli)
                    {
                        forAll(moments, mi)
                        {
                            moments[mi][cells[celli]] =
                                momentGenerator().moments()[mi][celli];
                        }
                    }

                }
                else if (source().setType() == topoSetSource::FACESETSOURCE)
                {
                    FatalErrorInFunction
                        << "Moments must be volume fields."
                        << abort(FatalError);
                }
            }
        }

        forAll(moments, mi)
        {
            moments[mi].write();
        }

        momentGenerator().writeDerivedFields(moments);
    }

    Info<< nl << "End\n" << endl;

    return 0;
}
