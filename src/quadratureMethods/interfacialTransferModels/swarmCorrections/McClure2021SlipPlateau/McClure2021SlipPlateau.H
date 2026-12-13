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
    Foam::interfacialTransfer::swarmCorrections::McClure2021SlipPlateau

Description
    Swarm correction of Ertekin et al. (2021) continued above the holdups
    it was fitted on, 0.3, by the slip levelling at a multiple of the
    terminal velocity of a single bubble,

    \f[
        C_s = k \left[f^{n/2}
            + \left(\frac{1 - \alpha}{\beta^2}\right)^{n/2}\right]^{2/n}
    \f]

    with f the factor of McClure2021, \f$\alpha\f$ the volume fraction of
    the whole dispersed phase and k the factor of surface-active compounds.
    The slip at the balance of drag and buoyancy, on the branch of the drag
    coefficient set by the Eotvos number, is
    \f$v_T \sqrt{(1 - \alpha)/C_s}\f$, \f$v_T\f$ the terminal velocity of
    a single bubble: with f alone it grows without bound as the liquid
    vanishes, with the second term it tends to \f$\beta v_T\f$. The
    default \f$\beta\f$, 2.4, is the plateau of the slip that Mezui et al.
    (2022) measured in the heterogeneous regime, at holdups of 0.30 to
    0.39; the slip of McClure2021 at 0.30 is 2.3 \f$v_T\f$. The exponent
    n, 25, is that of Simonnet et al. (2007). The factor differs from
    McClure2021 by less than 1e-3 below a holdup of 0.27 and by 2.4 % at
    0.30. The drag vanishes as the fraction of the liquid, and no bound of
    the holdup is needed.

    References
    \verbatim
        "Validation studies to assist in the development of scale and
        system independent CFD models for industrial bubble columns"
        E Ertekin, J M Kavanagh, D F Fletcher, D D McClure
        Chemical Engineering Research and Design
        Volume 171, Pages 1-12, 2021

        "Buoyancy-driven bubbly flows: scaling of velocities in bubble
        columns operated in the heterogeneous regime"
        Y Mezui, M Obligado, A Cartellier
        Journal of Fluid Mechanics
        Volume 952, A10, 2022
    \endverbatim

Usage
    \verbatim
    swarmCorrection
    {
        type            McClure2021SlipPlateau;
        kSurfactant     1;
        beta            2.4;
        n               25;
    }
    \endverbatim

    \table
        Property    | Description                           | Required | Default
        kSurfactant | Factor of surface-active compounds    | no       | 1
        beta        | Slip of the plateau over v_T          | no       | 2.4
        n           | Exponent joining the two regimes      | no       | 25
    \endtable

See also
    Foam::interfacialTransfer::swarmCorrections::McClure2021

SourceFiles
    McClure2021SlipPlateau.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferMcClure2021SlipPlateau_H
#define interfacialTransferMcClure2021SlipPlateau_H

#include "swarmCorrection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{

/*---------------------------------------------------------------------------*\
                  Class McClure2021SlipPlateau Declaration
\*---------------------------------------------------------------------------*/

class McClure2021SlipPlateau
:
    public swarmCorrection
{
    // Private data

        //- Factor of surface-active compounds
        const scalar kSurfactant_;

        //- Slip of the plateau over the terminal velocity of a bubble
        const scalar beta_;

        //- Exponent joining the two regimes
        const scalar n_;


public:

    //- Runtime type information
    TypeName("McClure2021SlipPlateau");


    // Constructors

        //- Construct from the dictionary of the correction
        McClure2021SlipPlateau(const dictionary& dict);


    //- Destructor
    virtual ~McClure2021SlipPlateau() = default;


    // Member Functions

        //- The factor of the drag of the dispersed node of the pair
        virtual tmp<volScalarField> Cs(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace swarmCorrections
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
