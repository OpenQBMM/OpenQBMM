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
    Foam::interfacialTransfer::bubbleNucleationModels::supersaturation

Description
    Nucleation of bubbles at a rate that grows as a power of the
    supersaturation beyond a threshold, the usual empirical form for the
    nucleation on the sites a liquid and its walls offer:

    \f[
        J =
        \left\{ \begin{array}{ll}
            C (S - S_c)^n & S > S_c \\
            0             & S \le S_c
        \end{array} \right.
    \f]

    per unit volume of the liquid and time.

    \vartable
        S       |  Supersaturation [-]
        C       |  Coefficient [1/m^3/s]
        S_c     |  Threshold supersaturation, at least 1 [-]
        n       |  Exponent [-]
    \endvartable

Usage
    \verbatim
    nucleation
    {
        type            supersaturation;
        species         CO2;
        C               1e10;
        Sc              1.5;
        n               1;
        diameter        fixed;
        d               1e-4;
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        C        | Coefficient [1/m^3/s]                | yes      |
        Sc       | Threshold supersaturation, >= 1      | yes      |
        n        | Exponent                             | yes      |
    \endtable

    The keywords species, diameter, d and sigma are those of
    Foam::interfacialTransfer::bubbleNucleationModel.

SourceFiles
    supersaturation.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_supersaturation_H
#define interfacialTransfer_supersaturation_H

#include "bubbleNucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace bubbleNucleationModels
{

/*---------------------------------------------------------------------------*\
                        Class supersaturation Declaration
\*---------------------------------------------------------------------------*/

class supersaturation
:
    public bubbleNucleationModel
{
    // Private data

        //- Coefficient [1/m^3/s]
        scalar C_;

        //- Threshold supersaturation
        scalar Sc_;

        //- Exponent
        scalar n_;


public:

    //- Runtime type information
    TypeName("supersaturation");


    // Constructors

        //- Construct from the dictionary of the model
        supersaturation(const dictionary& dict);


    //- Destructor
    virtual ~supersaturation() = default;


    // Member Functions

        //- The number of nuclei per unit volume of the liquid and time,
        //  from the supersaturation alone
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
