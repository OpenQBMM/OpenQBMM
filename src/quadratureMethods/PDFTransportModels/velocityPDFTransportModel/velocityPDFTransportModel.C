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

#include "velocityPDFTransportModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::velocityPDFTransportModel::velocityPDFTransportModel
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh,
    const List<supportType>& supports
)
:
    PDFTransportModel(name, dict, mesh),
    quadrature_(name, mesh, supports),
    momentAdvection_
    (
        velocityMomentAdvection::New
        (
            quadrature_.subDict("momentAdvection"),
            quadrature_,
            quadrature_.moments().supports()
        )
    ),
    rhoName_(dict.getOrDefault<word>("rho", "rho"))
{
    checkRealizableTransport(quadrature_.moments());
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PDFTransportModels::velocityPDFTransportModel::~velocityPDFTransportModel()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::PDFTransportModels::velocityPDFTransportModel::densityWeighted()
const
{
    return momentAdvection_().densityWeighted();
}


const Foam::volScalarField&
Foam::PDFTransportModels::velocityPDFTransportModel::rho() const
{
    const fvMesh& mesh = quadrature_.moments()[0].mesh();

    if (!mesh.foundObject<volScalarField>(rhoName_))
    {
        FatalErrorInFunction
            << "The moments are carried by a mass flux, and the density "
            << rhoName_ << " of the fluid is not in the registry of the "
            << "mesh." << nl
            << "    Name the density with rho in the dictionary of the "
            << "model." << nl
            << exit(FatalError);
    }

    return mesh.lookupObject<volScalarField>(rhoName_);
}


void Foam::PDFTransportModels::velocityPDFTransportModel::solveMomentEquations()
{
    // Solve moment transport equations
    updateImplicitMomentSource();

    forAll(quadrature_.moments(), momenti)
    {
        volVelocityMoment& m = quadrature_.moments()[momenti];
        // The moments of a mass-weighted distribution are conserved with
        // the density of the fluid
        fvScalarMatrix momentEqn
        (
            (densityWeighted() ? fvm::ddt(rho(), m) : fvm::ddt(m))
          + momentAdvection_().divMoments()[momenti]
         ==
            implicitMomentSource(m)
        );
        momentEqn.relax();
        momentEqn.solve();
    }

    // A source implicit in the moments relaxes them from the state the
    // transport has left: the moments it conserves have taken the whole of
    // their fluxes
    relaxMoments();

    quadrature_.updateQuadrature();
}


void Foam::PDFTransportModels::velocityPDFTransportModel::solve()
{
    momentAdvection_().update();

    solveMomentEquations();

    integrateSources();
}


void Foam::PDFTransportModels::velocityPDFTransportModel::advect()
{
    momentAdvection_().updateWithNodeFluxes();

    solveMomentEquations();
}


void Foam::PDFTransportModels::velocityPDFTransportModel::integrateSources()
{
    if (solveMomentSources())
    {
        this->explicitMomentSource();
    }
}


// ************************************************************************* //
