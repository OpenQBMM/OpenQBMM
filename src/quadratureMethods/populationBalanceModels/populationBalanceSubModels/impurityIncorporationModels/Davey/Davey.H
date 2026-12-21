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
    Foam::populationBalanceSubModels::impurityIncorporationModels::Davey

Description
    Kink-site adsorption model of Davey (J. Cryst. Growth 34 (1976) 109):
    adsorbed impurity reduces the kink density to n_s (1 - theta),

        theta = K X/(1 + K X),   K = exp(-deltaG/(R T)),
        G_L = G_0 (1 - theta),   r_inc = C theta,

    where X is the impurity mole fraction in the solution and deltaG the
    adsorption free energy. With concentrations per reference solvent volume,

        X = (Ci/Mi)/(Ci/Mi + C/Mh + rhoSolvent/Msolvent).

    \verbatim
        impurityIncorporationModel Davey;
        deltaG      -3.0e4;     // adsorption free energy [J/mol]
        Mi          0.02698;    // impurity molar mass [kg/mol]
        Mh          0.1361;     // host molar mass [kg/mol]
        Msolvent    0.018015;   // solvent molar mass [kg/mol]
        rhoSolvent  1000;       // solvent density [kg/m3]
    \endverbatim

SourceFiles
    Davey.C

\*---------------------------------------------------------------------------*/

#ifndef Davey_H
#define Davey_H

#include "adsorptionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class Davey Declaration
\*---------------------------------------------------------------------------*/

class Davey
:
    public adsorptionControlled
{
    // Private data

        //- Adsorption free energy [J/mol]
        scalar deltaG_;

        //- Molar masses of impurity, host and solvent [kg/mol]
        scalar Mi_;
        scalar Mh_;
        scalar Msolvent_;

        //- Solvent density [kg/m3]
        scalar rhoSolvent_;


protected:

    // Protected Member Functions

        //- Surface coverage in a cell
        virtual scalar calcCoverage(const label celli) const override;

        //- Growth inhibition factor in a cell for a given coverage
        virtual scalar calcGrowthFactor
        (
            const label celli,
            const scalar coverage
        ) const override;

public:

    //- Runtime type information
    TypeName("Davey");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        Davey
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~Davey() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
