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
    Foam::populationBalanceSubModels::impurityIncorporationModels::KubotaMullin

Description
    Kubota-Mullin model (J. Cryst. Growth 152 (1995) 203; Cryst. Res.
    Technol. 36 (2001) 749): Langmuir adsorption on active step sites and the
    arithmetic-mean step-pinning law,

        theta = K Ci/(1 + K Ci),
        G_L = G_0 max(1 - alpha theta, 0),   alpha = beta/(T sigma),
        r_inc = C theta.

    Growth stops below the critical supersaturation sigma_c = beta theta/T.
    Used with coolCrysBCFGrowth or coolCrysBirthSpreadGrowth it gives the
    laws of Kubota, Yokota and Mullin (J. Cryst. Growth 182 (1997) 86).

    The constant K may depend on the temperature, K exp(deltaG/(R T)): with
    K = k_ads,0/(k_des,0 rhoSolvent) and deltaG = deltaG_des - deltaG_ads it
    is that of Borsos et al. (Cryst. Growth Des. 16 (2016) 555), the
    concentration in the solution being per mass of solvent there.

    \verbatim
        impurityIncorporationModel KubotaMullin;
        K       K [-1 3 0 0 0 0 0] 80;
        beta    beta [0 0 0 1 0 0 0] 4.6;
        deltaG  0;              // optional [J/mol]
    \endverbatim

SourceFiles
    KubotaMullin.C

\*---------------------------------------------------------------------------*/

#ifndef KubotaMullin_H
#define KubotaMullin_H

#include "adsorptionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class KubotaMullin Declaration
\*---------------------------------------------------------------------------*/

class KubotaMullin
:
    public adsorptionControlled
{
    // Private data

        //- Langmuir constant of the impurity [m3/kg]
        scalar K_;

        //- Energy of the dependence of K on the temperature [J/mol]
        scalar deltaG_;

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
    TypeName("KubotaMullin");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        KubotaMullin
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~KubotaMullin() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
