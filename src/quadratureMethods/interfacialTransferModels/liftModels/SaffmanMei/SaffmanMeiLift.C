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

\*---------------------------------------------------------------------------*/

#include "SaffmanMeiLift.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"
#include "fvcCurl.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace liftModels
{
    defineTypeNameAndDebug(SaffmanMeiLift, 0);
    addToRunTimeSelectionTable(liftModel, SaffmanMeiLift, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::liftModels::SaffmanMeiLift::SaffmanMeiLift
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    liftModel(dict, pair)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::liftModels::SaffmanMeiLift::~SaffmanMeiLift()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::liftModels::SaffmanMeiLift::Cl
(
    const orderedPair& pair
) const
{
    const volScalarField& d = pair.dispersed().d();
    const volScalarField& nuc = pair.continuous().nu();

    // The shear rate and the slip are floored in the divisions; the
    // coefficient is zero where either is below the floor
    const dimensionedScalar smallShear(dimless/dimTime, SMALL);
    const dimensionedScalar smallSlip(dimVelocity, SMALL);

    const volScalarField G(mag(fvc::curl(pair.continuous().U())));
    const volScalarField magUr(pair.magUr());

    const volScalarField Re(pair.Re());
    const volScalarField ReOmega(G*sqr(d)/nuc);
    const volScalarField beta(max(G, smallShear)*d/(2*max(magUr, smallSlip)));

    // Saffman's force 6.46 mu a^2 |Ur| sqrt(G/nu), a = d/2, as the
    // coefficient of (pi d^3/6) rho_c |Ur| G
    const scalar CS = 6.46*3.0/(2.0*constant::mathematical::pi);

    const volScalarField ClS
    (
        CS/sqrt(max(ReOmega, dimensionedScalar(dimless, SMALL)))
    );

    // Mei's ratio to Saffman's coefficient on either side of Re = 40
    const volScalarField ratio
    (
        neg0(Re - scalar(40))
       *(
            (1 - 0.3314*sqrt(beta))*exp(-Re/10.0) + 0.3314*sqrt(beta)
        )
      + pos(Re - scalar(40))*0.0524*sqrt(beta*Re)
    );

    return pos(G - smallShear)*pos(magUr - smallSlip)*ClS*ratio;
}


// ************************************************************************* //
