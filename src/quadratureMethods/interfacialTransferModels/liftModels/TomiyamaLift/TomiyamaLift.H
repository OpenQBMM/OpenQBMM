/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::liftModels::TomiyamaLift

Description
    Lift coefficient of a bubble of Tomiyama et al. (2002), on the Eotvos
    number of the horizontal axis of the bubble and its Reynolds number:

    \f[
        C_l =
        \left\{ \begin{array}{ll}
            \min(0.288 \tanh(0.121 Re), f(Eo_H)) & Eo_H < 4 \\
            f(Eo_H)                              & 4 \le Eo_H < 10.7 \\
            -0.288                               & Eo_H \ge 10.7
        \end{array} \right.
    \f]

    \f[
        f(Eo_H) = 0.0010422 Eo_H^3 - 0.0159 Eo_H^2 - 0.0204 Eo_H + 0.474
    \f]

    \vartable
        Eo_H    | \f$ \vert \rho_c - \rho_d \vert g d_H^2/\sigma \f$ [-]
        d_H     | Horizontal axis of the bubble, \f$ d/E^{1/3} \f$ [m]
        E       | Aspect ratio of the pair, 1 without an aspectRatio model
        Re      | Reynolds number of the bubble [-]
        \sigma  | Surface tension of the pair, from the sigma list [N/m]
    \endvartable

    Reference
    \verbatim
        "Transverse migration of single bubbles in simple shear flows"
        A Tomiyama, H Tamai, I Zun, S Hosokawa
        Chemical Engineering Science
        Volume 57, Issue 11, Pages 1849-1858, 2002
    \endverbatim

Usage
    \verbatim
    sigma
    (
        (air and water) 0.07
    );

    aspectRatio
    (
        (air in water)
        {
            type    constant;
            E0      1.0;
        }
    );

    lift
    (
        (air in water)
        {
            type    Tomiyama;
        }
    );
    \endverbatim

See also
    Foam::interfacialTransfer::aspectRatioModel

SourceFiles
    TomiyamaLift.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferTomiyamaLift_H
#define interfacialTransferTomiyamaLift_H

#include "liftModel.H"
#include "aspectRatioModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace liftModels
{

/*---------------------------------------------------------------------------*\
                        Class TomiyamaLift Declaration
\*---------------------------------------------------------------------------*/

class TomiyamaLift
:
    public liftModel
{
    // Private data

        //- Surface tension of the pair
        const dimensionedScalar sigma_;

        //- Aspect ratio of the bubbles of the pair
        autoPtr<aspectRatioModel> aspectRatio_;


public:

    //- Runtime type information
    TypeName("Tomiyama");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        TomiyamaLift(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~TomiyamaLift();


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
