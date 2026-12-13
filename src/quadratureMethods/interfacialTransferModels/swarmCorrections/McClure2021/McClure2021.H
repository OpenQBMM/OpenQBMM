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
    Foam::interfacialTransfer::swarmCorrections::McClure2021

Description
    Swarm correction of Ertekin et al. (2021, Eqs. 1-3): the factor of
    Simonnet et al. (2007), modified, times a factor of surface-active
    compounds,

    \f[
        C_s = k f,
        \qquad
        f =
        \left\{ \begin{array}{ll}
            1         & f' \ge 1 \\
            0.8 f'    & f' < 1
        \end{array} \right.,
        \qquad
        f' = (1 - \alpha) \left[(1 - \alpha)^{25}
           + \left(\frac{4.8 \alpha}{1 - \alpha}\right)^{25}\right]^{-2/25}
    \f]

    with \f$\alpha\f$ the volume fraction of the whole dispersed phase,
    bounded by alphaMax, and k the factor of surface-active compounds: 1
    for water, 2 with 2-propanol and 0.75 with an antifoam. f is held at 1
    below a holdup of 0.160, where f' exceeds 1, and jumps to 0.8 where f'
    crosses 1, as published. The authors use it with Grace's drag for
    columns of 1 and 3 m, holdups up to 0.3 and superficial velocities up
    to 0.25 m/s.

    Reference
    \verbatim
        "Validation studies to assist in the development of scale and
        system independent CFD models for industrial bubble columns"
        E Ertekin, J M Kavanagh, D F Fletcher, D D McClure
        Chemical Engineering Research and Design
        Volume 171, Pages 1-12, 2021
    \endverbatim

Usage
    \verbatim
    swarmCorrection
    {
        type            McClure2021;
        kSurfactant     1;
        alphaMax        0.99;
    }
    \endverbatim

    \table
        Property    | Description                           | Required | Default
        kSurfactant | Factor of surface-active compounds    | no       | 1
        alphaMax    | Bound of the holdup, in (0, 1)        | no       | 0.99
    \endtable

See also
    Foam::interfacialTransfer::swarmCorrections::Simonnet

SourceFiles
    McClure2021.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferMcClure2021_H
#define interfacialTransferMcClure2021_H

#include "swarmCorrection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{

/*---------------------------------------------------------------------------*\
                        Class McClure2021 Declaration
\*---------------------------------------------------------------------------*/

class McClure2021
:
    public swarmCorrection
{
    // Private data

        //- Factor of surface-active compounds
        const scalar kSurfactant_;

        //- Holdup above which Simonnet's factor is held
        const scalar alphaMax_;


public:

    //- Runtime type information
    TypeName("McClure2021");


    // Constructors

        //- Construct from the dictionary of the correction
        McClure2021(const dictionary& dict);


    //- Destructor
    virtual ~McClure2021() = default;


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
