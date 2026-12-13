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
    Foam::interfacialTransfer::bubbleNucleationModels::classical

Description
    Nucleation rate of bubbles of the classical theory, per unit volume of
    the liquid and time, zero at or below saturation:

    \f[
        J = N_L f_0 \exp\left(-\frac{\Delta G^*}{k_B T}\right),
        \qquad
        \Delta G^* = \frac{16 \pi \sigma^3 \phi}{3 \Delta p^2},
        \qquad
        \phi = \frac{(2 - \cos\theta)(1 + \cos\theta)^2}{4}
    \f]

    with \f$\Delta p = (S - 1) p\f$, S the supersaturation, p the pressure
    of the liquid, T its temperature, \f$\sigma\f$ the surface tension,
    \f$N_L = c/m\f$ the number of dissolved molecules per unit volume, c
    their concentration [kg/m^3] and \f$m = W/N_A\f$ their mass. The
    frequency factor is \f$f_0 = (2 \sigma/(\pi m))^{1/2}\f$ of Blander and
    Katz (1975), or the value f0 of the dictionary. The factor \f$\phi\f$
    of a spherical cap of contact angle \f$\theta\f$, measured through the
    liquid (Jones et al., 1999), lowers the barrier on a surface: 1 where
    the liquid wets it (homogeneous nucleation), tending to 0 where the gas
    wets it. It is given through contactAngle or as phi; with neither, the
    nucleation is homogeneous.

    References
    \verbatim
        "Bubble nucleation in liquids"
        M Blander, J L Katz
        AIChE Journal
        Volume 21, Issue 5, Pages 833-848, 1975

        "Bubble nucleation from gas cavities - a review"
        S F Jones, G M Evans, K P Galvin
        Advances in Colloid and Interface Science
        Volume 80, Issue 1, Pages 27-50, 1999
    \endverbatim

Usage
    \verbatim
    nucleation
    {
        type            classical;
        species         CO2;
        sigma           0.072;
        contactAngle    170;        // or phi 1e-3; homogeneous without
        diameter        critical;
    }
    \endverbatim

    \table
        Property     | Description                        | Required | Default
        sigma        | Surface tension [N/m]              | yes      |
        contactAngle | Contact angle, in [0, 180) [deg]   | no       |
        phi          | Factor of the barrier, in (0, 1]   | no       | 1
        f0           | Frequency factor [1/s]             | no       | f_0 above
    \endtable

    The keywords species, diameter and d are those of
    Foam::interfacialTransfer::bubbleNucleationModel.

Note
    Homogeneous nucleation of carbon dioxide in water at atmospheric
    pressure needs a supersaturation of order 1000.

SourceFiles
    classicalNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_classicalNucleation_H
#define interfacialTransfer_classicalNucleation_H

#include "bubbleNucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace bubbleNucleationModels
{

/*---------------------------------------------------------------------------*\
                          Class classical Declaration
\*---------------------------------------------------------------------------*/

class classical
:
    public bubbleNucleationModel
{
    // Private data

        //- Factor of the barrier of a surface, one where homogeneous
        scalar phi_;

        //- Frequency factor [1/s]; negative for that of Blander and Katz
        scalar f0_;


public:

    //- Runtime type information
    TypeName("classical");


    // Constructors

        //- Construct from the dictionary of the model
        classical(const dictionary& dict);


    //- Destructor
    virtual ~classical() = default;


    // Member Functions

        //- The factor of the barrier of a surface of contact angle theta
        //  [deg], measured through the liquid
        static scalar phi(const scalar theta);

        //- The factor of the barrier of the model
        scalar phi() const
        {
            return phi_;
        }

        //- The frequency factor for a gas of molar mass W [kg/kmol]: the
        //  one of the dictionary, or that of Blander and Katz
        scalar f0(const scalar W) const;

        //- The number of nuclei per unit volume of the liquid and time
        virtual scalar J
        (
            const scalar S,
            const scalar p,
            const scalar T,
            const scalar c,
            const scalar W
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace bubbleNucleationModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
