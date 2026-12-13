/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::denseAG::kineticTheoryModels::nonEquilibrium
Description
    Kinetic theory model of a particle phase in which the granular
    temperature solves its transport equation, with production by the mean
    shear, collisional dissipation and the exchange with the fluid by drag
    (van Wachem, 2000, Eq. 3.20).

    Reference
    \verbatim
        "Derivation, implementation, and validation of computer simulation
         models for gas-solid fluidized beds",
        van Wachem, B.G.M.,
        Ph.D. Thesis, Delft University of Technology, Amsterdam, 2000.
    \endverbatim

    There are no default model coefficients.

SourceFiles
    nonEquilibrium.C

\*---------------------------------------------------------------------------*/

#ifndef nonEquilibrium_H
#define nonEquilibrium_H

#include "kineticTheoryModel.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace kineticTheoryModels
{

/*---------------------------------------------------------------------------*\
                           Class nonEquilibrium Declaration
\*---------------------------------------------------------------------------*/

class nonEquilibrium
:
    public kineticTheoryModel
{
    // Protected data

        //- Prandtl number of the granular energy
        dimensionedScalar alphaTheta_;


public:

    //- Runtime type information
    TypeName("nonEquilibrium");


    // Constructors

        //- Construct from components
        nonEquilibrium
        (
            const dictionary& dict,
            const phaseModel& phase
        );


    //- Destructor
    virtual ~nonEquilibrium();


    // Member Functions

        //- Solve the kinetic theory equations
        virtual void solve
        (
            const volScalarField& beta,
            const volScalarField& alpha,
            const volTensorField& gradU,
            const volSymmTensorField D
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace kineticTheoryModels
} // End namespace denseAG
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
