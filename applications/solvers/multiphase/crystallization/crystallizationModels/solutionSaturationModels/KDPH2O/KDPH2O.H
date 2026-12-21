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
    Foam::solutionSaturationModels::KDPH2O

Description
    Temperature-dependent solubility of anhydrous potassium dihydrogen
    phosphate (KDP) in water.

    The published correlation returns kg KDP per kg water:

        r(T_C) = 9.3027e-5*T_C^2 - 9.7629e-5*T_C + 0.2087

    This model converts it to kg KDP per m3 water using rhoSolvent.

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModels_KDPH2O_H
#define solutionSaturationModels_KDPH2O_H

#include "solutionSaturationModel.H"

namespace Foam
{
namespace solutionSaturationModels
{

class KDPH2O
:
    public solutionSaturationModel
{
    dimensionedScalar rhoSolvent_;

    scalar saturationConcentration(const scalar temperatureKelvin) const;

public:

    TypeName("KDPH2O");

    KDPH2O(const dictionary& dict, const objectRegistry& db);

    virtual ~KDPH2O() = default;

    virtual tmp<volScalarField> Csat
    (
        const volScalarField& T
    ) const;
};

} // End namespace solutionSaturationModels
} // End namespace Foam

#endif

// ************************************************************************* //
