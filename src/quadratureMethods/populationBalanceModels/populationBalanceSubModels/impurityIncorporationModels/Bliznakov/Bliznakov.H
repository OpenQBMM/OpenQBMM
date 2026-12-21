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
    Foam::populationBalanceSubModels::impurityIncorporationModels::Bliznakov

Description
    Linear occupation model of Bliznakov, as written by Kubota and Mullin
    (J. Cryst. Growth 152 (1995) 203) and Rauls et al. (J. Cryst. Growth 213
    (2000) 116): the growth rate interpolates between the pure value G_0 and
    the limiting value G_R at full coverage,

        theta = K Ci/(1 + K Ci),
        G_L = G_0 [1 - (1 - G_R/G_0) theta],
        r_inc = C theta.

    \verbatim
        impurityIncorporationModel Bliznakov;
        K                   K [-1 3 0 0 0 0 0] 80;
        limitingGrowthRatio 0.2;    // G_R/G_0 in [0, 1]
    \endverbatim

SourceFiles
    Bliznakov.C

\*---------------------------------------------------------------------------*/

#ifndef Bliznakov_H
#define Bliznakov_H

#include "adsorptionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class Bliznakov Declaration
\*---------------------------------------------------------------------------*/

class Bliznakov
:
    public adsorptionControlled
{
    // Private data

        //- Langmuir constant of the impurity [m3/kg]
        scalar K_;

        //- Ratio of the limiting to the pure growth rate, G_R/G_0
        scalar limitingGrowthRatio_;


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
    TypeName("Bliznakov");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        Bliznakov
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~Bliznakov() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
