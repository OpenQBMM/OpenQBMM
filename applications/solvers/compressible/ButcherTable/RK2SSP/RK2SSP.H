/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2017-2019 Jeffrey Heylmun
    Copyright (C) 2021-2026 Alberto Passalacqua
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
    Foam::ButcherTables::RK2SSP

Description
    Strong-stability-preserving Runge-Kutta scheme of two stages and second
    order (Shu and Osher, 1988):

    \f[
        U^{(1)} = U^n + \Delta t L(U^n),
        \qquad
        U^{n+1} = \frac{1}{2} U^n + \frac{1}{2} U^{(1)}
          + \frac{1}{2} \Delta t L(U^{(1)})
    \f]

    Reference
    \verbatim
        "Efficient implementation of essentially non-oscillatory
        shock-capturing schemes"
        C-W Shu, S Osher
        Journal of Computational Physics
        Volume 77, Pages 439-471, 1988
    \endverbatim

SourceFiles
    RK2SSP.C

\*---------------------------------------------------------------------------*/

#ifndef RK2SSP_H
#define RK2SSP_H

#include "ButcherTable.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace ButcherTables
{

/*---------------------------------------------------------------------------*\
                        Class RK2SSP Declaration
\*---------------------------------------------------------------------------*/

class RK2SSP : public ButcherTable
{
public:

    //- Runtime type information
    TypeName("RK2SSP");

    // Constructor
    RK2SSP(const fvMesh& mesh);

    //- Destructor
    virtual ~RK2SSP();

    // Public Functions

        //- Number of steps
        virtual label nSteps() const
        {
            return 2;
        }

        //- Conserved variable coeffients
        virtual List<scalarList> conservedVariablesCoeffs() const;

        //- Flux coefficients
        virtual List<scalarList> fluxCoeffs() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace ButcherTables
} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
