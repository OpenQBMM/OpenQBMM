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
    Foam::populationBalanceSubModels::growthModels::coolCrysBirthSpreadGrowth

Description
    Pure-solution growth rate of the two-dimensional nucleation mechanism as
    used by Kubota, Yokota and Mullin (J. Cryst. Growth 182 (1997) 86),

        G_0 = A sigma^(5/6) exp(-B/sigma),

    for sigma > 0 and zero otherwise. The impurity factor 1 - sigma_c/sigma of
    that work is supplied by the KubotaMullin impurity incorporation model.

    \verbatim
        growthModel     coolCrysBirthSpreadGrowth;
        A               A [0 1 -1 0 0 0 0] 1e-6;
        B               0.05;
    \endverbatim

SourceFiles
    coolCrysBirthSpreadGrowth.C

\*---------------------------------------------------------------------------*/

#ifndef coolCrysBirthSpreadGrowth_H
#define coolCrysBirthSpreadGrowth_H

#include "coolCrysBCFGrowth.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                Class coolCrysBirthSpreadGrowth Declaration
\*---------------------------------------------------------------------------*/

class coolCrysBirthSpreadGrowth
:
    public coolCrysBCFGrowth
{
protected:

    // Protected Member Functions

        //- Growth rate for a positive relative supersaturation
        virtual scalar growthLaw(const scalar sigma) const override;


public:

    //- Runtime type information
    TypeName("coolCrysBirthSpreadGrowth");


    // Constructors

        //- Construct from components
        coolCrysBirthSpreadGrowth
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~coolCrysBirthSpreadGrowth() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace growthModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
