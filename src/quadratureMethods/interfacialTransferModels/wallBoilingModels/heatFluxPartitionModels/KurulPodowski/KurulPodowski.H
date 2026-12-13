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
    Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski

Description
    Partition of the heat flux of a boiling wall of Kurul and Podowski
    (1991), with the closures of the wall boiling of OpenFOAM: conduction
    to the liquid, quenching and evaporation on the wet share \f$f_L\f$ of
    the wall, convection to the vapour on the dry share. The residual at
    the wall temperature T is

    \f[
        r(T) = f_L \left[A_1 h_c (T - T_c) + A_2 h_q \max(T - T_c, 0)
          + A_{2e} \frac{d \rho_v f L}{6}\right]
          + (1 - f_L) h_G (T - T_G) - q_w
    \f]

    with \f$A_2 = \min(\pi d^2 N A_l/4, 1)\f$, \f$A_{2e} = \min(\pi d^2 N
    A_l/4, 5)\f$, \f$A_1 = \max(1 - A_2, 10^{-4})\f$, \f$A_l = 4.8
    \exp(-Ja/80)\f$, and the quenching coefficient \f$h_q = 2 \kappa_L f
    \sqrt{t_w/(\pi a_L)}\f$, \f$t_w = 0.8/f\f$, of Del Valle and Kenning.
    N is the density of nucleation sites, d and f the departure diameter
    and frequency, \f$h_c\f$ the conduction coefficient from the wall to
    the cell centre, \f$T_c\f$ and \f$T_G\f$ the temperatures of the liquid
    and vapour of the cell, \f$h_G\f$ the coefficient of convection to the
    vapour, \f$q_w\f$ the wall heat flux, \f$\kappa_L\f$ and \f$a_L\f$ the
    conductivity and diffusivity of the liquid, L the latent heat and
    \f$Ja = \rho_L C_{p,L} (T_{sat} - T_c)/(\rho_v L)\f$.

Usage
    \verbatim
    partition
    {
        type            KurulPodowski;
    }
    \endverbatim

SourceFiles
    KurulPodowski.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_KurulPodowski_H
#define interfacialTransfer_KurulPodowski_H

#include "heatFluxPartitionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatFluxPartitionModels
{

/*---------------------------------------------------------------------------*\
                        Class KurulPodowski Declaration
\*---------------------------------------------------------------------------*/

class KurulPodowski
:
    public heatFluxPartitionModel
{
public:

    //- Runtime type information
    TypeName("KurulPodowski");


    // Constructors

        //- Construct from the dictionary of the model
        KurulPodowski(const dictionary& dict);


    //- Destructor
    virtual ~KurulPodowski() = default;


    // Member Functions

        //- The share of the wet wall a bubble influences, 4.8 exp(-Ja/80)
        virtual scalar influenceArea(const scalar Ja) const;

        //- The coefficient of the quenching, 2 kappa_L f sqrt(0.8/f/(pi
        //  a_L)) on the thermal diffusivity a_L of the liquid
        virtual scalar quenchingCoefficient
        (
            const scalar kappaL,
            const scalar rhoL,
            const scalar CpL,
            const scalar f
        ) const;

        //- The partition at T less the flux, f_L [A_1 h_c (T - T_c) + A_2
        //  h_q max(T - T_c, 0) + A_2e d rho_v f L/6]
        //  + (1 - f_L) h_G (T - T_G) - q_w
        virtual scalar residual
        (
            const scalar T,
            const scalar N,
            const scalar d,
            const scalar Al,
            const scalar hc,
            const scalar hq,
            const scalar Tc,
            const scalar rhoV,
            const scalar f,
            const scalar L,
            const scalar qw,
            const scalar fL,
            const scalar hG,
            const scalar TG
        ) const;

        //- The share of the wall whose bubbles evaporate, min(pi d^2 N
        //  A_l/4, 5)
        virtual scalar evaporationArea
        (
            const scalar N,
            const scalar d,
            const scalar Al
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}
}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
