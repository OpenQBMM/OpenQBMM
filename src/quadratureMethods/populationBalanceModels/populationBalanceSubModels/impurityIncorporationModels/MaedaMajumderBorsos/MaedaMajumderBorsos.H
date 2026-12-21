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
    Foam::populationBalanceSubModels::impurityIncorporationModels::
    MaedaMajumderBorsos

Description
    Interfacial distribution model of Maeda et al. (Cryst. Res. Technol. 41
    (2006) 955) as used by Majumder and Nagy (Chem. Eng. Sci. 101 (2013) 593)
    and Borsos et al. (Cryst. Growth Des. 16 (2016) 555),

        Kd = 1 - (1 - Ke) [Gmin km(G_L)/(G_L km(Gmin))]^(1/2),
        km(G) = G/[1 - exp(-G/km0)],

    with the impurity mole fractions on a solvent-free basis,

        chiSol = (Ci/Mi)/(Ci/Mi + C/Mh),   chiC = partitionScale Kd chiSol,
        r_inc = chiC/(1 - chiC) Mi/Mh.

    Those of other impurities are neglected in the mole fractions.

    Kd is zero below the growth rate at which the square-root term reaches
    one over 1 - Ke, outside the fitted range of the correlation.

    \verbatim
        impurityIncorporationModel MaedaMajumderBorsos;
        Ke              0.999;
        Gmin            Gmin [0 1 -1 0 0 0 0] 4.5e-10;
        km0             km0 [0 1 -1 0 0 0 0] 3.89348e-4;
        Mi              0.02698;    // [kg/mol]
        Mh              0.1361;     // [kg/mol]
        partitionScale  1.0;        // optional
    \endverbatim

SourceFiles
    MaedaMajumderBorsos.C

\*---------------------------------------------------------------------------*/

#ifndef MaedaMajumderBorsos_H
#define MaedaMajumderBorsos_H

#include "partitionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class MaedaMajumderBorsos Declaration
\*---------------------------------------------------------------------------*/

class MaedaMajumderBorsos
:
    public partitionControlled
{
    // Private data

        //- Thermodynamic distribution coefficient
        scalar Ke_;

        //- Growth rate at which distribution does not occur [m/s]
        scalar Gmin_;

        //- Mass-transfer coefficient without growth [m/s]
        scalar km0_;

        //- Molar masses of impurity and host [kg/mol]
        scalar Mi_;
        scalar Mh_;

        //- Multiplier of the solid mole fraction
        scalar partitionScale_;


    // Private Member Functions

        //- Mass-transfer coefficient with growth
        scalar massTransferCoefficient(const scalar growthRate) const;


protected:

    // Protected Member Functions

        //- Not used: the deposit ratio is formed from mole fractions
        virtual scalar partitionCoefficient
        (
            const label celli,
            const scalar growthRate
        ) const override;

        //- Deposit ratio chiC/(1 - chiC) Mi/Mh
        virtual scalar latticeDepositRatio
        (
            const label celli,
            const scalar growthRate
        ) const override;

public:

    //- Runtime type information
    TypeName("MaedaMajumderBorsos");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        MaedaMajumderBorsos
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~MaedaMajumderBorsos() = default;


    // Member Functions

        //- Effective distribution coefficient Kd, zero where negative
        scalar distributionCoefficient(const scalar growthRate) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
