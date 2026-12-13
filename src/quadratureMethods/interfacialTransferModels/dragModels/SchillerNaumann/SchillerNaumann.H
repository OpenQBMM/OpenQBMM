/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::dragModels::SchillerNaumann

Description
    Drag of a sphere of Schiller and Naumann (1935):

    \f[
        C_d Re =
        \max \left[
            24 (1 + 0.15 Re^{0.687}), \; 0.44 \max(Re, Re_{res})
        \right]
    \f]

    with \f$Re_{res}\f$ the residual Reynolds number residualRe. The two
    branches meet at \f$Re = 989\f$, so that the coefficient is continuous
    in the slip.

    Reference
    \verbatim
        "A drag coefficient correlation"
        L Schiller, A Naumann
        Zeitschrift des Vereins Deutscher Ingenieure
        Volume 77, Pages 318-320, 1935
    \endverbatim

Usage
    \verbatim
    drag
    (
        (air in water)
        {
            type            SchillerNaumann;
            residualRe      1e-3;

            swarmCorrection
            {
                type        none;
            }
        }
    );
    \endverbatim

    \table
        Property   | Description                       | Required | Default
        residualRe | Residual Reynolds number          | yes      |
    \endtable

SourceFiles
    SchillerNaumann.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSchillerNaumann_H
#define interfacialTransferSchillerNaumann_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{

/*---------------------------------------------------------------------------*\
                       Class SchillerNaumann Declaration
\*---------------------------------------------------------------------------*/

class SchillerNaumann
:
    public dragModel
{
    // Private data

        //- Reynolds number below which the drag of the Newton regime is
        //  taken at this value
        const dimensionedScalar residualRe_;


public:

    //- Runtime type information
    TypeName("SchillerNaumann");


    // Constructors

        //- Construct from the dictionary of the model
        SchillerNaumann
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~SchillerNaumann();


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
