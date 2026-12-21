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
    Foam::populationBalanceSubModels::nucleationModels::CNTNucleation

Description
    Nuclei of one size, formed at the rate of the classical theory of
    nucleation,

    \f[
        J = A \exp\left(-\frac{B}{\sigma^2}\right),
    \f]

    and none at or below saturation. The relative supersaturation sigma takes
    the place of ln(1 + sigma), which it equals to the first order. The size
    is a length.

    \table
        Property             | Description                  | Required | Default
        A                    | Rate at large sigma [1/(m^3 s)] | yes   |
        B                    | Coefficient of the barrier   | yes      |
        nucleationSize       | Size x_0 of a nucleus        | yes      |
        supersaturationField | Name of the field sigma      | no       | sigma
    \endtable

SourceFiles
    CNTNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef CNTNucleation_H
#define CNTNucleation_H

#include "nucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                       Class CNTNucleation Declaration
\*---------------------------------------------------------------------------*/

class CNTNucleation
:
    public nucleationModel
{
    // Private data

        //- Rate of nucleation without a barrier
        const dimensionedScalar A_;

        //- Coefficient of the barrier
        const scalar B_;

        //- Size of a nucleus
        const dimensionedScalar nucleationSize_;

        //- Relative supersaturation
        const volScalarField& sigma_;


    // Private Member Functions

        //- Nuclei formed per unit volume and time in a cell [1/(m^3 s)]
        virtual scalar rate(const label celli) const;


public:

    //- Runtime type information
    TypeName("CNTNucleation");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        CNTNucleation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~CNTNucleation() = default;


    // Member Functions

        //- Rate of nucleation times the size of a nucleus to the given
        //  order, J x_0^k
        virtual scalar nucleationSource
        (
            const label& momentOrder,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace nucleationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
