/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::breakupKernels::exponentialBreakup

Description
    Exponential breakup kernel, a law of the diameter d of a particle,
    \f[
        K_b = C_b \exp\left(c \, d^3\right)
        \quad \mathrm{for} \quad \xi \ge \xi_{min},
    \f]
    zero below, with \f$C_b\f$ the entry Cb, 1 1/s by default, c the entry
    expCoeff, 0.1 1/m3 by default, \f$\xi\f$ the size abscissa and
    \f$\xi_{min}\f$ the entry minAbscissa, 0 by default. The diameter is
    that of the sphere of the abscissa (quadratureNode), the abscissa itself
    on a length.

SourceFiles
    exponentialBreakup.C

\*---------------------------------------------------------------------------*/

#ifndef exponentialBreakup_H
#define exponentialBreakup_H

#include "breakupKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{

/*---------------------------------------------------------------------------*\
                    Class exponentialBreakup Declaration
\*---------------------------------------------------------------------------*/

class exponentialBreakup
:
    public breakupKernel
{
private:

    // Private data

        //- Minimum value of the abscissa to apply the model
        scalar minAbscissa_;

        //- Exponent of the kernel
        dimensionedScalar expCoeff_;

public:

        //- Runtime type information
        TypeName("exponential");


    // Constructors

        //- Construct from components
        exponentialBreakup
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~exponentialBreakup();


    // Member Functions

        //- A fatal error: the kernel is a law of the diameter of a
        //  particle, which nodeKb takes
        virtual scalar Kb
        (
            const scalar& abscissa,
            const label celli,
            const label environment = 0
        ) const;

        //- Breakup frequency of a node of the given size abscissa and
        //  diameter [1/s]
        virtual scalar nodeKb
        (
            const scalar& abscissa,
            const scalar& d,
            const scalar& rho,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace breakupKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
