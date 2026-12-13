/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2017-2019 Jeffrey Heylmun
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
    Foam::ButcherTable

Description
    Abstract base class of the explicit Runge-Kutta schemes of the
    compressible solvers, which give their coefficients in the form of Shu
    and Osher (1988). With \f$ U^{(0)} = U^n \f$ and s stages:

    \f[
        U^{(i+1)} = \sum_{j \le i} c_{ij} U^{(j)}
          + \Delta t \sum_{j \le i} f_{ij} L(U^{(j)}),
        \qquad U^{n+1} = U^{(s)}
    \f]

    where L is the time derivative of the conserved variables. The rows of
    c sum to one; conservedVariablesCoeffs returns c and fluxCoeffs f, row i
    of each of length i + 1.

    Reference
    \verbatim
        "Efficient implementation of essentially non-oscillatory
        shock-capturing schemes"
        C-W Shu, S Osher
        Journal of Computational Physics
        Volume 77, Pages 439-471, 1988
    \endverbatim

SourceFiles
    ButcherTable.C

\*---------------------------------------------------------------------------*/

#ifndef ButcherTable_H
#define ButcherTable_H

#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class ButcherTable Declaration
\*---------------------------------------------------------------------------*/

class ButcherTable
{

public:

    //- Runtime type information
    TypeName("ButcherTable");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            ButcherTable,
            dictionary,
            (
                const fvMesh& mesh
            ),
            (mesh)
        );


    // Constructor
    ButcherTable(const fvMesh& mesh);

    // Selector
    static autoPtr<ButcherTable> New(const fvMesh& mesh);

    //- Destructor
    virtual ~ButcherTable();


    // Member Functions

        //- Number of steps
        virtual label nSteps() const = 0;

        //- Conserved variable coeffients
        virtual List<scalarList> conservedVariablesCoeffs() const = 0;

        //- Flux coefficients
        virtual List<scalarList> fluxCoeffs() const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
