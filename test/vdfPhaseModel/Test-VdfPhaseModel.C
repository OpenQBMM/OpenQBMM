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
    Test-VdfPhaseModel

Description
    Checks the diameters and the volume fraction of a vdfPhaseModel on a
    case of droplets of 20 and 60 um, 1e9 and 2e8 per m^3, with the density
    of the liquid of the case. The size is a length (caseLength), a volume
    (caseVolume) or a mass (caseMass) and the weights number densities, or
    the size a mass and the weights volume fractions
    (caseVolumeFractionMass), told apart by their dimensions. A droplet is
    a sphere: of volume pi d^3/6 on a length, its mass over the density on
    a mass.

    - The diameter of each node is the size on a length, and otherwise that
      of a sphere of its volume, (6 v/pi)^(1/3), bounded below by minD, to
      1e-14.
    - The diameters of the nodes that carry droplets are the 20 and 60 um
      of the case, to 1e-9.
    - The mean diameter is m_1/m_0 on a length, and otherwise that of the
      volume of the mean size m_1/m_0, to 1e-14.
    - The volume fraction is the sum over the nodes of the number density
      times the volume of a droplet, to 1e-12.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "phaseModel.H"
#include "vdfPhaseModel.H"

using namespace Foam;
using Foam::vdf::phaseModel;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;

void check(const word& name, const scalar error, const scalar tolerance)
{
    nChecks++;

    if (error <= tolerance)
    {
        Info<< "    passed: " << name << " (" << error << ")" << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name << " (" << error << ", tolerance "
            << tolerance << ")" << nl;
    }
}


//- The largest relative difference between two fields, infinite where one
//  is not finite
scalar relativeError(const scalarField& a, const scalarField& b)
{
    scalar err = 0;

    forAll(a, i)
    {
        if (!std::isfinite(a[i]) || !std::isfinite(b[i]))
        {
            return GREAT;
        }

        err = max(err, mag(a[i] - b[i])/max(mag(b[i]), VSMALL));
    }

    return err;
}


int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary phaseProperties
    (
        IOobject
        (
            "phaseProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const word fluidName(phaseProperties.get<word>("continuousPhase"));
    const word dilutePhaseName(phaseProperties.get<word>("dilutePhase"));

    phaseModel fluid(mesh, phaseProperties, fluidName);

    autoPtr<phaseModel> dilutePhase
    (
        new vdf::vdfPhaseModel(mesh, phaseProperties, dilutePhaseName)
    );

    const velocityQuadratureApproximation& quadrature =
        mesh.lookupObject<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", dilutePhaseName)
        );

    const label sizeIndex = quadrature.nodes()[0].sizeIndex();
    const dimensionSet sizeDim
    (
        quadrature.nodes()[0].abscissae()[sizeIndex].dimensions()
    );
    const bool lengthSize = (sizeDim == dimLength);
    const bool massSize = (sizeDim == dimMass);
    const bool volumeFractions =
        (quadrature.nodes()[0].weight().dimensions() == dimless);

    Info<< nl << "Size of dimensions " << sizeDim << ", "
        << (lengthSize ? "length" : massSize ? "mass" : "volume")
        << ", weights "
        << (volumeFractions ? "volume fractions" : "number densities") << nl;

    const scalar pi = constant::mathematical::pi;
    const scalarField& rho = dilutePhase->rho().primitiveField();
    const scalar minD =
        phaseProperties.subDict(dilutePhaseName).getOrDefault<scalar>
        (
            "minD",
            1e-6
        );

    //- The volume of a droplet of the size x
    auto volume = [&](const scalarField& x) -> tmp<scalarField>
    {
        if (lengthSize)
        {
            return tmp<scalarField>(pi/6*pow3(x));
        }

        return massSize ? tmp<scalarField>(x/rho) : tmp<scalarField>(x);
    };

    //- The diameter of a droplet of the size x, bounded below by minD
    auto diameter = [&](const scalarField& x) -> tmp<scalarField>
    {
        if (lengthSize)
        {
            return tmp<scalarField>(max(x, minD));
        }

        return tmp<scalarField>(max(cbrt(6*volume(x)/pi), minD));
    };

    // * * * * * * * * * * * * * * Node diameters  * * * * * * * * * * * * //

    scalar worstNode = 0;
    scalar dSmall = GREAT;
    scalar dLarge = 0;
    scalarField alphaNodes(mesh.nCells(), Zero);

    forAll(quadrature.nodes(), nodei)
    {
        const scalarField& x =
            quadrature.nodes()[nodei].abscissae()[sizeIndex].primitiveField();
        const scalarField& w =
            quadrature.nodes()[nodei].weight().primitiveField();

        const scalarField v(volume(x));
        const scalarField n
        (
            volumeFractions ? scalarField(w/max(v, VSMALL)) : w
        );

        worstNode = max
        (
            worstNode,
            relativeError
            (
                dilutePhase->d(nodei)().primitiveField(),
                diameter(x)
            )
        );

        alphaNodes += n*v;

        // The nodes that carry the droplets of the case; the others hold a
        // weight of round-off or none
        if (n[0] > 1e6)
        {
            const scalar d = dilutePhase->d(nodei)().primitiveField()[0];

            dSmall = min(dSmall, d);
            dLarge = max(dLarge, d);
        }
    }

    check
    (
        "diameter of every node, " + Foam::name(quadrature.nodes().size())
      + " nodes",
        worstNode,
        1e-14
    );

    check("smallest diameter 20 um", mag(dSmall - 2e-5)/2e-5, 1e-9);
    check("largest diameter 60 um", mag(dLarge - 6e-5)/6e-5, 1e-9);

    // * * * * * * * * * * * * * * Mean diameter  * * * * * * * * * * * * * //

    labelList order0(quadrature.momentOrders()[0].size(), 0);
    labelList order1(order0);
    order1[sizeIndex] = 1;

    const scalarField m0(quadrature.moments()(order0).primitiveField());
    const scalarField m1(quadrature.moments()(order1).primitiveField());

    // The mean size, whose diameter is the mean diameter
    const scalarField sizeMean(m1/m0);

    check
    (
        "mean diameter",
        relativeError
        (
            dilutePhase->d()().primitiveField(),
            lengthSize ? sizeMean : diameter(sizeMean)()
        ),
        1e-14
    );

    // * * * * * * * * * * * * * * Volume fraction  * * * * * * * * * * * * //

    const scalar alphaCase =
        1e9*pi/6*pow3(2e-5) + 2e8*pi/6*pow3(6e-5);

    check
    (
        "volume fraction, sum over the nodes",
        relativeError
        (
            dilutePhase->volumeFraction()().primitiveField(),
            alphaNodes
        ),
        1e-12
    );

    check
    (
        "volume fraction of the case",
        relativeError
        (
            dilutePhase->volumeFraction()().primitiveField(),
            scalarField(mesh.nCells(), alphaCase)
        ),
        1e-12
    );

    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nChecks << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nChecks << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
