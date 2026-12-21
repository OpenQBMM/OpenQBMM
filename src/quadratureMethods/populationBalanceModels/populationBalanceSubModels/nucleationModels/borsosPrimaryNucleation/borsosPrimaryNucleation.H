/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::populationBalanceSubModels::nucleationModels::borsosPrimaryNucleation

Description
    Primary nucleation as used by Borsos et al. (2016), on the ratio
    S = 1 + sigma = C/C_sat,

    \f[
        J = k_{p0} \exp\left(-\frac{E_p}{R T}\right)
            \exp\left(-\frac{k_e}{\ln^2 S}\right),
    \f]

    and none at or below saturation. The size of the nuclei is a length.

    \table
        Property             | Description                  | Required | Default
        kp0                  | Coefficient k_p0 [1/(m^3 s)] | yes      |
        Ep                   | Activation energy [J/mol]    | yes      |
        ke                   | Coefficient of the barrier   | yes      |
        TField               | Name of the temperature      | no       | T
        nucleationSize       | Size x_0 of a nucleus        | yes      |
        supersaturationField | Name of the field sigma      | no       | sigma
    \endtable

SourceFiles
    borsosPrimaryNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef borsosPrimaryNucleation_H
#define borsosPrimaryNucleation_H

#include "nucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                  Class borsosPrimaryNucleation Declaration
\*---------------------------------------------------------------------------*/

class borsosPrimaryNucleation
:
    public nucleationModel
{
    // Private data

        //- Coefficient of the rate of nucleation
        const dimensionedScalar kp0_;

        //- Activation energy
        const dimensionedScalar Ep_;

        //- Coefficient of the barrier
        const scalar ke_;

        //- Size of a nucleus
        const dimensionedScalar nucleationSize_;

        //- Relative supersaturation
        const volScalarField& sigma_;

        //- Temperature
        const volScalarField& T_;


    // Private Member Functions

        //- Nuclei formed per unit volume and time in a cell [1/(m^3 s)]
        virtual scalar rate(const label celli) const;


public:

    //- Runtime type information
    TypeName("borsosPrimaryNucleation");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        borsosPrimaryNucleation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~borsosPrimaryNucleation() = default;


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
