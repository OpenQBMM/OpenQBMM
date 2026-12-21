/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2016-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2023 Alberto Passalacqua
    Copyright (C) 2026 Junjie Li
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

#include "solidContentNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

namespace
{

Foam::word resolveSolidContentMomentName
(
    const Foam::dictionary& dict,
    const Foam::fvMesh& mesh,
    const Foam::word& momentGroup
)
{
    if (dict.found("m3Name"))
    {
        const Foam::word configuredName(dict.lookup("m3Name"));

        if (!mesh.foundObject<Foam::volScalarField>(configuredName))
        {
            FatalIOErrorInFunction(dict)
                << "Configured third-moment field '" << configuredName
                << "' was not found in the mesh object registry."
                << exit(Foam::FatalIOError);
        }

        return configuredName;
    }

    const Foam::word bivariateName
    (
        Foam::IOobject::groupName
        (
            Foam::IOobject::groupName("moment", "3_0"),
            momentGroup
        )
    );

    if (mesh.foundObject<Foam::volScalarField>(bivariateName))
    {
        return bivariateName;
    }

    const Foam::word legacyBivariateName
    (
        Foam::IOobject::groupName
        (
            Foam::IOobject::groupName("moment", "30"),
            momentGroup
        )
    );

    if (mesh.foundObject<Foam::volScalarField>(legacyBivariateName))
    {
        return legacyBivariateName;
    }

    const Foam::word legacyName
    (
        Foam::IOobject::groupName
        (
            Foam::IOobject::groupName("moment", "3"),
            momentGroup
        )
    );

    if (mesh.foundObject<Foam::volScalarField>(legacyName))
    {
        return legacyName;
    }

    FatalIOErrorInFunction(dict)
        << "No third-moment field was found. Tried bivariate field '"
        << bivariateName << "' and legacy field '" << legacyName << "'. "
        << "Set m3Name explicitly to use another field."
        << exit(Foam::FatalIOError);

    return bivariateName;
}

}

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{
    defineTypeNameAndDebug(solidContentNucleation, 0);

    addToRunTimeSelectionTable
    (
        nucleationModel,
        solidContentNucleation,
        dictionary
    );
}
}
}

Foam::populationBalanceSubModels::nucleationModels::solidContentNucleation::solidContentNucleation
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    nucleationModel(dict, mesh),
    kb_("kb", inv(dimVolume*dimTime), dict),
    powCoeff_(readScalar(dict.lookup("powCoeff"))),
    m3Crit_(readScalar(dict.lookup("m3Crit"))),
    r_(readScalar(dict.lookup("r"))),
    momentGroup_(dict.lookupOrDefault<word>("momentGroup", "populationBalance")),
    m3Name_(resolveSolidContentMomentName(dict, mesh, momentGroup_)),
    sigma_
    (
        mesh.lookupObject<volScalarField>("sigma")
    ),
    m3_
    (
        mesh.lookupObject<volScalarField>(m3Name_)
    ),
    JField_
    (
        IOobject
        (
            "nucleationRate",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", inv(dimVolume*dimTime), 0.0)
    ),
    d_nucleation_
    (
        "d_nucleation",
        dimLength,
        dict.lookupOrDefault<scalar>("d_nucleation", dict.lookupOrDefault<scalar>("deltaWidth", 1.0e-6))
    )

{}

Foam::populationBalanceSubModels::nucleationModels::solidContentNucleation::~solidContentNucleation()
{}

Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::solidContentNucleation::nucleationSource
(
    const label& momentOrder,
    const label celli,
    const label environment
) const
{
    const scalar sigmaVal = sigma_[celli];
    const scalar d_nucleation = d_nucleation_.value();
    const scalar inhibition =
        1.0/(1.0 + std::pow(m3_[celli]/m3Crit_, r_));

    const scalar J =
        kb_.value()
      * std::pow(max(sigmaVal, scalar(0)), powCoeff_)
      * inhibition;

    const scalar nucleationSource = J * std::pow(d_nucleation, momentOrder);

    const_cast<volScalarField&>(JField_)[celli] = J;

    return nucleationSource;
}

// ************************************************************************* //
