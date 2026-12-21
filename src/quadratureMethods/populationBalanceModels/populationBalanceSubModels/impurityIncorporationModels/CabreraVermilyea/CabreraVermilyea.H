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
    CabreraVermilyea

Description
    Cabrera-Vermilyea step pinning with the geometric-mean law (Cabrera and
    Vermilyea, in Growth and Perfection of Crystals, Wiley, 1958, p. 393),
    written with the Kubota-Mullin relation rho_c/l = alpha theta,

        theta = K Ci/(1 + K Ci),
        G_L = G_0 [max(1 - 2 alpha theta, 0)]^(1/2),   alpha = beta/(T sigma),
        r_inc = C theta.

    \verbatim
        impurityIncorporationModel CabreraVermilyea;
        K       K [-1 3 0 0 0 0 0] 80;
        beta    beta [0 0 0 1 0 0 0] 4.6;
    \endverbatim

SourceFiles
    CabreraVermilyea.C

\*---------------------------------------------------------------------------*/

#ifndef CabreraVermilyea_H
#define CabreraVermilyea_H

#include "adsorptionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class CabreraVermilyea Declaration
\*---------------------------------------------------------------------------*/

class CabreraVermilyea
:
    public adsorptionControlled
{
    // Private data

        //- Langmuir constant of the impurity [m3/kg]
        scalar K_;

        //- Effectiveness parameter beta = gamma a/(kB Ls) [K]
        scalar beta_;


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
    TypeName("CabreraVermilyea");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        CabreraVermilyea
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~CabreraVermilyea() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
