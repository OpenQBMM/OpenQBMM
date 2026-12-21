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
    Foam::populationBalanceSubModels::impurityIncorporationModels::CAM

Description
    Competitive adsorption model of Martins, Rocha and Rein (Cryst. Growth
    Des. 6 (2006) 2814): solute and impurity compete for the same sites,

        theta = Ki Ci/(Ki Ci + Ks C + 1),   G_L = G_0 (1 - theta),
        r_inc = C theta.

    \verbatim
        impurityIncorporationModel CAM;
        Ki      Ki [-1 3 0 0 0 0 0] 83.93;
        Ks      Ks [-1 3 0 0 0 0 0] 4.366e-4;
    \endverbatim

SourceFiles
    CAM.C

\*---------------------------------------------------------------------------*/

#ifndef CAM_H
#define CAM_H

#include "adsorptionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class CAM Declaration
\*---------------------------------------------------------------------------*/

class CAM
:
    public adsorptionControlled
{
    // Private data

        //- Impurity adsorption equilibrium coefficient [m3/kg]
        scalar Ki_;

        //- Solute adsorption equilibrium coefficient [m3/kg]
        scalar Ks_;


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
    TypeName("CAM");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        CAM
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~CAM() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
