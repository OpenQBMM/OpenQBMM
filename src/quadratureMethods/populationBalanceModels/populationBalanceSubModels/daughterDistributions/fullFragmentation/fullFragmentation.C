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

#include "fullFragmentation.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace daughterDistributions
{
    defineTypeNameAndDebug(fullFragmentation, 0);

    addToRunTimeSelectionTable
    (
        daughterDistribution,
        fullFragmentation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::daughterDistributions::fullFragmentation
::fullFragmentation
(
    const dictionary& dict
)
:
    daughterDistribution(dict),
    primarySize_("primarySize", dimLength, dict)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::daughterDistributions::fullFragmentation
::~fullFragmentation()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::daughterDistributions::fullFragmentation
::mD
(
    const label& order,
    const scalar& abscissa
) const
{
    // A particle no larger than a primary particle does not break: its
    // daughters are the particle itself
    if (abscissa <= primarySize_.value())
    {
        return pow(abscissa, order);
    }

    return
        pow3(abscissa/primarySize_.value())
       *pow(primarySize_.value(), order);
}


Foam::scalar
Foam::populationBalanceSubModels::daughterDistributions::fullFragmentation
::mDMass
(
    const label& order,
    const scalar& abscissa
) const
{
    const scalar x0 =
        Foam::constant::mathematical::pi/6.0*pow3(primarySize_.value());

    // As in mD, a particle no larger than a primary particle does not break
    if (abscissa <= x0)
    {
        return pow(abscissa, order);
    }

    return abscissa/x0*pow(x0, order);
}


Foam::scalar
Foam::populationBalanceSubModels::daughterDistributions::fullFragmentation
::cellMDMass
(
    const label& order,
    const scalar& abscissa,
    const scalar& d,
    const label celli
) const
{
    // A parent no larger than a primary particle does not break, nor one of
    // no size
    if (d <= primarySize_.value())
    {
        return pow(abscissa, order);
    }

    const scalar ratio = pow3(d/primarySize_.value());

    return ratio*pow(abscissa/ratio, order);
}

// ************************************************************************* //
