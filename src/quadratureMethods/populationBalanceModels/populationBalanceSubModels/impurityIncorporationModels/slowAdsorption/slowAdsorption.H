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
    slowAdsorption

Description
    Slow adsorption after F. Fevotte and G. Fevotte (Chem. Eng. Sci. 65
    (2010) 3191). The coverage relaxes to the Langmuir equilibrium value with
    the adsorption time tau,

        d(thetaC)/dt = (thetaEq - thetaC)/tau,   thetaEq = K Ci/(1 + K Ci),
        G_L = G_0 max(1 - alpha thetaC, 0),      r_inc = C thetaC.

    Approximation: thetaC is a cell field shared by all crystals in the cell
    and advected with the carrier flux. The original model carries one
    coverage per crystal, starting from zero at its birth; that requires a
    third internal coordinate. Newly born crystals therefore take the cell
    coverage here instead of zero.

    \verbatim
        impurityIncorporationModel slowAdsorption;
        K       K [-1 3 0 0 0 0 0] 80;
        tau     tau [0 0 1 0 0 0 0] 600;
        alpha   1.0;
        phi     phi;            // carrier flux (default phi)
    \endverbatim

SourceFiles
    slowAdsorption.C

\*---------------------------------------------------------------------------*/

#ifndef slowAdsorption_H
#define slowAdsorption_H

#include "adsorptionControlled.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class slowAdsorption Declaration
\*---------------------------------------------------------------------------*/

class slowAdsorption
:
    public adsorptionControlled
{
    // Private data

        //- Langmuir constant of the impurity [m3/kg]
        scalar K_;

        //- Adsorption time [s]
        scalar tau_;

        //- Impurity effectiveness factor
        scalar alpha_;

        //- Carrier volumetric flux
        const surfaceScalarField& phi_;

        //- Coverage of the crystals in a cell
        volScalarField thetaC_;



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
    TypeName("slowAdsorption");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        slowAdsorption
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~slowAdsorption() = default;


    // Member Functions

        //- Advance the coverage over the time step
        virtual void preUpdate() override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
