/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::interfacialTransfer::liftModels::SaffmanMeiLift

Description
    Shear lift of a small sphere of Saffman (1965), with the correction of
    Mei (1992) for a finite Reynolds number, for bubbles of 10 to 100 um at
    Reynolds numbers 1 to 10. Saffman's coefficient, positive (a sphere
    that lags the fluid migrates to its faster side), is corrected by Mei's
    fit, valid for \f$Re \le 100\f$ and \f$0.005 < \beta < 0.4\f$:

    \f[
        C_{l,S} = \frac{3.084}{\sqrt{Re_\omega}},
        \qquad
        \frac{C_l}{C_{l,S}} =
        \left\{ \begin{array}{ll}
            (1 - 0.3314 \sqrt{\beta}) e^{-Re/10} + 0.3314 \sqrt{\beta}
                & Re \le 40 \\
            0.0524 \sqrt{\beta Re} & Re > 40
        \end{array} \right.
    \f]

    with \f$Re = |U_r| d/\nu_c\f$, \f$Re_\omega = G d^2/\nu_c\f$,
    \f$\beta = G d/(2 |U_r|)\f$, \f$U_r\f$ the slip of the sphere, d its
    diameter and \f$G = |\nabla \times U_c|\f$ the shear rate. The
    coefficient is zero where the shear rate or the slip is below SMALL.

    References
    \verbatim
        "The lift on a small sphere in a slow shear flow"
        P G Saffman
        Journal of Fluid Mechanics
        Volume 22, Pages 385-400, 1965

        "An approximate expression for the shear lift force on a spherical
        particle at finite Reynolds number"
        R Mei
        International Journal of Multiphase Flow
        Volume 18, Pages 145-147, 1992
    \endverbatim

Usage
    \verbatim
    lift
    (
        (air in water)
        {
            type    SaffmanMei;
        }
    );
    \endverbatim

SourceFiles
    SaffmanMeiLift.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSaffmanMeiLift_H
#define interfacialTransferSaffmanMeiLift_H

#include "liftModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace liftModels
{

/*---------------------------------------------------------------------------*\
                        Class SaffmanMeiLift Declaration
\*---------------------------------------------------------------------------*/

class SaffmanMeiLift
:
    public liftModel
{
public:

    //- Runtime type information
    TypeName("SaffmanMei");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        SaffmanMeiLift(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~SaffmanMeiLift();


    // Member Functions

        //- Lift coefficient of the dispersed node of the pair
        virtual tmp<volScalarField> Cl(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace liftModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
