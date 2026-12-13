/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2020-2022 OpenCFD Ltd.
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
    Foam::GolubWelsch

Description
    Gaussian quadrature from the coefficients of the three-term recurrence
    relationship of the monic orthogonal polynomials associated to a measure.

    The abscissae of the quadrature are the eigenvalues of the Jacobi matrix
    of the recurrence relationship
    \f[
        J =
        \left[ \begin{array}{cccc}
            \alpha_0    & \sqrt{\beta_1} &                &        \\
            \sqrt{\beta_1} & \alpha_1    & \sqrt{\beta_2} &        \\
                        & \ddots         & \ddots         & \ddots \\
        \end{array} \right]
    \f]
    and the weights are \f$ w_i = m_0 q_{0i}^2 \f$, where \f$ q_{0i} \f$ is
    the first component of the eigenvector associated to the i-th eigenvalue.
    The eigenvalue problem of the tridiagonal matrix is solved by the QL
    algorithm with implicit shifts of Foam::EigenMatrix, accumulating only
    the first row of the rotations.

    Reference
    \verbatim
        "Calculation of Gauss quadrature rules"
        G H Golub, J H Welsch
        Mathematics of Computation
        Volume 23, Issue 106, Pages 221-230, 1969
    \endverbatim

SourceFiles
    GolubWelschI.H

\*---------------------------------------------------------------------------*/

#ifndef GolubWelsch_H
#define GolubWelsch_H

#include "scalarList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class GolubWelsch Declaration
\*---------------------------------------------------------------------------*/

class GolubWelsch
{
    // Private data

        //- Diagonal of the Jacobi matrix, overwritten with its eigenvalues
        scalarList d_;

        //- Sub-diagonal of the Jacobi matrix, consumed by the QL sweep
        scalarList e_;

        //- First row of the accumulated product of the Givens rotations
        scalarList q_;


    // Private member functions

        //- Grow the work lists to hold nNodes entries; they never shrink
        inline void resizeWork(const label nNodes);

        //- Eigenvalues of the symmetric tridiagonal matrix stored in d_ and
        //  e_, by the QL algorithm with implicit shifts, accumulating the
        //  rotations on q_ alone
        inline void symmTridiagonalQL(const label nNodes);


public:

    // Constructors

        //- Construct null
        inline GolubWelsch();

        //- Construct with room for nNodes
        inline explicit GolubWelsch(const label nNodes);


    // Member Functions

        //- Compute the Gaussian quadrature of nNodes nodes from the
        //  recurrence relationship and the moment of order zero; beta[0]
        //  does not enter the Jacobi matrix and is not read
        inline void quadrature
        (
            const UList<scalar>& alpha,
            const UList<scalar>& beta,
            const label nNodes,
            const scalar m0,
            UList<scalar>& abscissae,
            UList<scalar>& weights
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "GolubWelschI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
