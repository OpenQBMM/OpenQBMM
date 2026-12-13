/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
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

\*---------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"

#include "anisotropicGaussian.H"
#include "equilibrium.H"
#include "nonEquilibrium.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
    typedef kineticTheoryModels::anisotropicGaussian
        <kineticTheoryModels::equilibrium> equilibriumAG;

    defineTemplateTypeNameAndDebug(equilibriumAG, 0);

    addNamedToRunTimeSelectionTable
    (
        kineticTheoryModel,
        equilibriumAG,
        dictionary,
        equilibriumAG
    );

    typedef kineticTheoryModels::anisotropicGaussian
        <kineticTheoryModels::nonEquilibrium> nonEquilibriumAG;

    defineTemplateTypeNameAndDebug(nonEquilibriumAG, 0);

    addNamedToRunTimeSelectionTable
    (
        kineticTheoryModel,
        nonEquilibriumAG,
        dictionary,
        nonEquilibriumAG
    );
}
}

// ************************************************************************* //
