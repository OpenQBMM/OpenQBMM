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

#ifndef sumFrequency_H
#define sumFrequency_H

#include "crystalCollisionFrequency.H"

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace crystalCollisionFrequencies
{

class sumFrequency
:
    public crystalCollisionFrequency
{
    PtrList<dictionary> componentDicts_;
    PtrList<crystalCollisionFrequency> components_;

public:

    TypeName("sum");

    sumFrequency
    (
        const dictionary& dict,
        const fvMesh& mesh
    );

    virtual ~sumFrequency();

    virtual void update();

    virtual scalar beta
    (
        const scalar& d1,
        const scalar& d2,
        const vector& Ur,
        const label celli
    ) const;
};

} // End namespace crystalCollisionFrequencies
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

#endif

// ************************************************************************* //
