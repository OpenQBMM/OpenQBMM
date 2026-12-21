/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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

// Shear-induced aggregate breakage: Xiao et al., CEJ 538 (2026), Eq. 32-33.
#ifndef shearPowerLawBreakup_H
#define shearPowerLawBreakup_H

#include "breakupKernel.H"

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{
class shearPowerLawBreakup : public breakupKernel
{
    scalar sizeExponent_;
    scalar shearExponent_;
    dimensionedScalar bStar_;
    const volScalarField& nu_;
    const volScalarField& epsilon_;

public:
    TypeName("shearPowerLawBreakup");
    shearPowerLawBreakup(const dictionary& dict, const fvMesh& mesh);
    virtual scalar Kb
    (
        const scalar& abscissa,
        const label celli,
        const label environment = 0
    ) const;
};
}
}
}
#endif
