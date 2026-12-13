/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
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
    reconstructPointDistribution

Description
    Reconstructs the number density function of a univariate distribution at
    points from its moments, by the extended quadrature method of moments
    (EQMOM).

    For each phase listed in system/pointDistributionDict, the moments, or
    their means (moment.\<orders\>.\<phase\>Mean) with useMean, are sampled at
    the probes of the phase. The largest odd number of realizable moments is
    inverted with the extendedMomentInversion of
    constant/quadratureProperties.\<phase\>, and the density, divided by the
    moment of order zero, is written at nSamples points (100 by default)
    between xMin and xMax, by default the range of the secondary abscissae.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fieldMomentInversion.H"
#include "supportType.H"
#include "univariateMomentSet.H"
#include "extendedMomentInversion.H"
#include "mappedPtrList.H"
#include "probes.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Utility to reconstructs a number density function in a point from its "
        " moments."
    );

    #include "addTimeOptions.H"
    #include "setRootCase.H"
    #include "createTime.H"

    // The latest time, or the one closest to the option -time
    instantList Times = runTime.times();

    label startTime = Times.size() - 1;

    if (args.found("time"))
    {
        Foam::scalar timeValue = args.get<scalar>("time");
        startTime = Foam::Time::findClosestTimeIndex(Times, timeValue);
    }

    runTime.setTime(Times[startTime], startTime);

    #include "createMesh.H"

    Info<< "Reading pointDistributionDict" << nl << endl;

    IOdictionary distDict
    (
        IOobject
        (
            "pointDistributionDict",
            mesh.time().system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    List<word> phases(distDict.lookup("phases"));

    for (label phasei = 0; phasei < phases.size(); phasei++)
    {
        word phaseName = phases[phasei];
        const dictionary& phaseDict(distDict.subDict(phaseName));
        const dictionary& probesDict(phaseDict.subDict("probes"));
        Switch useMean(phaseDict.lookup("useMean"));

        Info<< "Reading quadratureProperties." << phaseName << endl;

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
        label nSamples = phaseDict.lookupOrDefault<label>("nSamples", 100);

        label nSecondaryNodes =
            quadratureDict.subDict("extendedMomentInversion")
            .lookupOrDefault<label>
            (
                "nSecondaryNodes",
                nMoments + 1
            );

        // Probes of the phase and directory of their output
        fileName probeDir;
        fileName probeSubDir = phaseName + "Probes";
        probes mProbes(probeSubDir, runTime, probesDict);
        #if (OPENFOAM > 2506)
        const label nProbes = mProbes.probeModel().size();
        #else
        const label nProbes = mProbes.size();
        #endif

        if (mesh.name() != polyMesh::defaultRegion)
        {
            probeSubDir = probeSubDir/mesh.name();
        }

        probeSubDir = "postProcessing"/probeSubDir/mesh.time().timeName();

        if (Pstream::parRun())
        {
            probeDir = runTime.path()/".."/probeSubDir;
        }
        else
        {
            probeDir = runTime.path()/probeSubDir;
        }

        probeDir.clean();
        mkDir(probeDir);

        unsigned int p = IOstream::defaultPrecision() + 7;
        autoPtr<OFstream> outputFile;

        if (Pstream::master())
        {
            outputFile.reset(new OFstream(probeDir/"quadrature"));

            outputFile() << "# Quadrature" << nl
                        << '#' << setw(p - 1)
                        << "abscissae" << ' ' << setw(p - 9)
                        << "n" << endl;
        }

        // Values of every moment at the probes
        mappedList<scalarList> momentProbes
        (
            nMoments,
            momentOrders,
            scalarList(nProbes)
        );

        // Sample the moment fields at the probes
        forAll(momentOrders, mi)
        {
            const labelList& momentOrder = momentOrders[mi];
            word momentName
            (
                IOobject::groupName
                (
                    IOobject::groupName
                    (
                        "moment",
                        mappedPtrList<scalar>::listToWord(momentOrder)
                    ),
                    phaseName
                )
            );

            if (useMean)
            {
                momentName += "Mean";
            }

            Info<<"Reading " << momentName << endl;

            volScalarField momenti
            (
                IOobject
                (
                    momentName,
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            );

            #if (OPENFOAM > 2506)
            momentProbes(momentOrder) =
                mProbes.probeModel().template sample<scalar>(momenti);
            #else
            momentProbes(momentOrder) = mProbes.sample(momenti);
            #endif
        }

        for (label probei = 0; probei < nProbes; ++probei)
        {
            autoPtr<extendedMomentInversion> EQMOM
            (
                extendedMomentInversion::New
                (
                    quadratureDict.subDict("extendedMomentInversion"),
                    nMoments,
                    nSecondaryNodes
                )
            );

            univariateMomentSet moments
            (
                nMoments,
                supportType::RPlus,
                SMALL,
                SMALL
            );

            forAll(moments, mi)
            {
                moments(momentOrders[mi][0]) =
                    momentProbes(momentOrders[mi])[probei];
            }

            // EQMOM inverts an odd number of moments: the moments beyond the
            // largest odd number of realizable ones are zeroed
            label nRealizableMoments = moments.nRealizableMoments();

            if (nRealizableMoments % 2 == 0)
            {
                nRealizableMoments--;
            }

            for (label mi = nRealizableMoments; mi < nMoments; mi++)
            {
                moments(momentOrders[mi][0]) = 0.0;
            }

            EQMOM->invert(moments);

            const scalarRectangularMatrix& sAbscissae
            (
                EQMOM->secondaryAbscissae()
            );

            // Density at nSamples points between xMin and xMax, divided by
            // the moment of order zero
            scalarField x(nSamples, Zero);

            scalar xMax =
                phaseDict.lookupOrDefault<scalar>("xMax", max(sAbscissae));

            scalar xMin =
                phaseDict.lookupOrDefault<scalar>("xMin", min(sAbscissae));

            scalar dx = (xMax - xMin)/(nSamples - 1);

            forAll(x, i)
            {
                x[i] = xMin + dx*i;
            }

            scalarField w(EQMOM->f(x)/moments(0));

            if (Pstream::master())
            {
                forAll(w, i)
                {
                    outputFile() << ' ' << setw(p) << x[i]
                                << ' ' << setw(p) << w[i]
                                << endl;
                }
            }
        }
    }

    Info<< nl << "End\n" << endl;

    return 0;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
