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

Class
    Foam::populationBalanceSubModels::nucleationModels::areaNucleation

Description
    The nucleation of deltaNucleation slowed down by the area of the crystals
    in the cell, taken as the second moment m_2 of the length,

    \f[
        J = k_b \sigma^b \exp(-\alpha m_2).
    \f]

    \table
        Property     | Description                          | Required | Default
        alpha        | Coefficient of the area [m]          | yes      |
        m2Name       | Second moment | no | moment.2.populationBalance
    \endtable

    The other entries are those of deltaNucleation.

SourceFiles
    areaNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef areaNucleation_H
#define areaNucleation_H

#include "deltaNucleation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                       Class areaNucleation Declaration
\*---------------------------------------------------------------------------*/

class areaNucleation
:
    public deltaNucleation
{
    // Private data

        //- Coefficient of the area
        const dimensionedScalar alpha_;

        //- Second moment of the length
        const volScalarField& m2_;


    // Private Member Functions

        //- Nuclei formed per unit volume and time in a cell [1/(m^3 s)]
        virtual scalar rate(const label celli) const;


public:

    //- Runtime type information
    TypeName("areaNucleation");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        areaNucleation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~areaNucleation() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace nucleationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
