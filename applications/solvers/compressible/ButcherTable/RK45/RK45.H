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
    Foam::ButcherTables::RK45

Description
    Classical Runge-Kutta scheme of four stages and fourth order, each stage
    taken from the state of the start of the step:

    \f[
        U^{(1)} = U^n + \frac{\Delta t}{2} L(U^n),
        \quad
        U^{(2)} = U^n + \frac{\Delta t}{2} L(U^{(1)}),
        \quad
        U^{(3)} = U^n + \Delta t L(U^{(2)})
    \f]

    \f[
        U^{n+1} = U^n + \frac{\Delta t}{6}
        \left[
            L(U^n) + 2 L(U^{(1)}) + 2 L(U^{(2)}) + L(U^{(3)})
        \right]
    \f]

    Reference
    \verbatim
        "Numerical methods for ordinary differential equations"
        J C Butcher
        John Wiley & Sons, Third edition, 2016
    \endverbatim

SourceFiles
    RK45.C

\*---------------------------------------------------------------------------*/

#ifndef RK45_H
#define RK45_H

#include "ButcherTable.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace ButcherTables
{

/*---------------------------------------------------------------------------*\
                        Class RK45 Declaration
\*---------------------------------------------------------------------------*/

class RK45 : public ButcherTable
{
public:

    //- Runtime type information
    TypeName("RK45");

    // Constructor
    RK45(const fvMesh& mesh);

    //- Destructor
    virtual ~RK45();

    // Public Functions

        //- Number of steps
        virtual label nSteps() const
        {
            return 4;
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
