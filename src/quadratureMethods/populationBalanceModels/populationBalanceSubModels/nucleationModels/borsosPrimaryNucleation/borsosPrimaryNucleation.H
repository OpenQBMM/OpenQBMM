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

Class
    Foam::populationBalanceSubModels::nucleationModels::
    borsosPrimaryNucleation

Description
    Primary-nucleation expression used by Borsos et al. (2016):

        Bp = kp0 exp(-Ep/(R T)) exp(-ke/sqr(log(C/Csat)))

    Nucleation is zero at and below saturation. The returned source for a
    length moment of order q is Bp*pow(Lnucleation, q).

\*---------------------------------------------------------------------------*/

#ifndef borsosPrimaryNucleation_H
#define borsosPrimaryNucleation_H

#include "nucleationModel.H"

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

class borsosPrimaryNucleation
:
    public nucleationModel
{
    dimensionedScalar kp0_;
    dimensionedScalar Ep_;
    dimensionedScalar R_;
    scalar ke_;
    scalar nucleationScale_;
    const volScalarField& T_;
    const volScalarField& C_;
    const volScalarField& Csat_;
    volScalarField rate_;
    dimensionedScalar Lnucleation_;

public:

    TypeName("borsosPrimaryNucleation");

    borsosPrimaryNucleation(const dictionary& dict, const fvMesh& mesh);

    virtual ~borsosPrimaryNucleation();

    virtual scalar nucleationSource
    (
        const label& momentOrder,
        const label celli,
        const label environment = 0
    ) const;
};

} // End namespace nucleationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

#endif

// ************************************************************************* //
