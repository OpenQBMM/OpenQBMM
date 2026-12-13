/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "segregated.H"
#include "fvcGrad.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{
    defineTypeNameAndDebug(segregated, 0);
    addToRunTimeSelectionTable(dragModel, segregated, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::dragModels::segregated::segregated
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    dragModel(dict, pair),
    m_("m", dimless, dict),
    n_("n", dimless, dict)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::dragModels::segregated::~segregated()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::dragModels::segregated::CdRe
(
    const orderedPair& pair
) const
{
    FatalErrorInFunction
        << "The segregated drag model has no drag coefficient: it gives "
        << "its coefficient K itself." << nl
        << exit(FatalError);

    return tmp<volScalarField>();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::dragModels::segregated::K
(
    const orderedPair& pair
) const
{
    const phaseState& phase1 = pair.dispersed();
    const phaseState& phase2 = pair.continuous();
    const fvMesh& mesh = pair.mesh();

    const volScalarField& alpha1 = phase1.alpha();
    const volScalarField& alpha2 = phase2.alpha();

    const volScalarField& rho1 = phase1.rho();
    const volScalarField& rho2 = phase2.rho();
    const volScalarField& nu1 = phase1.nu();
    const volScalarField& nu2 = phase2.nu();

    const dimensionedScalar residualAlpha
    (
        phase1.residualAlpha() + phase2.residualAlpha()
    );

    volScalarField L
    (
        IOobject
        (
            "L",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("L", dimLength, 0),
        zeroGradientFvPatchField<scalar>::typeName
    );
    L.primitiveFieldRef() = cbrt(mesh.V());
    L.correctBoundaryConditions();

    volScalarField I(alpha1/max(alpha1 + alpha2, residualAlpha));

    // The share of the node of the second phase among its nodes, so that
    // the second phase is not counted once per node
    if (phase2.nNodes() > 1)
    {
        I *= alpha2/max(phase2.phaseAlpha(), phase2.residualAlpha());
    }

    const volScalarField magGradI(max(mag(fvc::grad(I)), residualAlpha/L));

    const volScalarField muI(rho1*nu1*rho2*nu2/(rho1*nu1 + rho2*nu2));

    const volScalarField muAlphaI
    (
        alpha1*rho1*nu1*alpha2*rho2*nu2
       /(
            max(alpha1, phase1.residualAlpha())*rho1*nu1
          + max(alpha2, phase2.residualAlpha())*rho2*nu2
        )
    );

    // The density of the mixture of the two phases
    const volScalarField rho
    (
        phase1.phaseAlpha()*rho1 + phase2.phaseAlpha()*rho2
    );

    const volScalarField ReI(rho*pair.magUr()/(magGradI*muI));

    const volScalarField lambda(m_*ReI + n_*muAlphaI/muI);

    return lambda*sqr(magGradI)*muI;
}


// ************************************************************************* //
