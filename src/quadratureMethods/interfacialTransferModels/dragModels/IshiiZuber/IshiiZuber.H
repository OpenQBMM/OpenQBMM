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
    Foam::interfacialTransfer::dragModels::IshiiZuber

Description
    Drag of bubbles in a swarm of Ishii and Zuber (1979), on the viscosity
    of the mixture \f$\mu_m = \mu_c (1 - \alpha)^{-2.5 \mu^*}\f$, with
    \f$\mu^* = (\mu_d + 0.4 \mu_c)/(\mu_d + \mu_c)\f$ and
    \f$Re_m = Re \mu_c/\mu_m\f$:

    \f[
        C_{d,vis} = \frac{24}{Re_m} (1 + 0.1 Re_m^{0.75})
            \ (Re_m \le 1000), \quad 0.44 \ (Re_m > 1000),
        \qquad
        C_{d,cap} = \frac{8}{3} (1 - \alpha)^2,
        \qquad
        C_{d,dis} = \frac{2}{3} Eo^{1/2} E(F)^2,
        \qquad
        E(F) = \frac{1 + 17.67 F^{6/7}}{18.67 F},
        \qquad
        F = \frac{\mu_c}{\mu_m} (1 - \alpha)^{1/2}
    \f]

    The coefficient is \f$\min(C_{d,dis}, C_{d,cap})\f$ where the distorted
    one exceeds the viscous one, and \f$C_{d,vis}\f$ otherwise; the model
    returns \f$C_d Re\f$, Re on \f$\mu_c\f$. \f$\alpha\f$ is the volume
    fraction of the whole dispersed phase and Eo the Eotvos number of the
    node on the surface tension of its pair. \f$1 - \alpha\f$ in
    \f$\mu_m\f$ and F are at least 1e-3.

    References
    \verbatim
        "Drag coefficient and relative velocity in bubbly, droplet or
        particulate flows"
        M Ishii, N Zuber
        AIChE Journal
        Volume 25, Issue 5, Pages 843-855, 1979

        "One-dimensional drift-flux model and constitutive equations for
        relative motion between phases in various two-phase flow regimes"
        M Ishii
        Argonne National Laboratory, Report ANL-77-47, 1977
    \endverbatim

Usage
    \verbatim
    drag
    (
        (air in water)
        {
            type            IshiiZuber;

            swarmCorrection
            {
                type        none;
            }
        }
    );
    \endverbatim

    The keyword residualRe is accepted and not used.

SourceFiles
    IshiiZuber.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferIshiiZuber_H
#define interfacialTransferIshiiZuber_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{

/*---------------------------------------------------------------------------*\
                        Class IshiiZuber Declaration
\*---------------------------------------------------------------------------*/

class IshiiZuber
:
    public dragModel
{
    // Private data

        //- Surface tension of the pair
        const dimensionedScalar sigma_;


public:

    //- Runtime type information
    TypeName("IshiiZuber");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        IshiiZuber(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~IshiiZuber() = default;


    // Member Functions

        //- Drag coefficient times the Reynolds number
        virtual tmp<volScalarField> CdRe(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace dragModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
