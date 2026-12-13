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
    Foam::interfacialTransfer::enhancementModels::surfaceRenewal

Description
    Enhancement factor of the surface renewal theory of Danckwerts for a
    reaction of pseudo-first order:

    \f[
        E = (1 + Ha^2)^{1/2}
    \f]

    the form models of the chemisorption of carbon dioxide in bubble
    columns take. It is 1 without reaction and tends to Ha for a fast
    reaction.

Usage
    \verbatim
    enhancement
    {
        CO2
        {
            type            surfaceRenewal;
            reactant        OH;
            A               7.8524e11;
            Ta              5484.76;
        }
    }
    \endverbatim

See also
    Foam::interfacialTransfer::enhancementModel

SourceFiles
    surfaceRenewal.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfersurfaceRenewalEnhancement_H
#define interfacialTransfersurfaceRenewalEnhancement_H

#include "enhancementModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace enhancementModels
{

/*---------------------------------------------------------------------------*\
                       Class surfaceRenewal Declaration
\*---------------------------------------------------------------------------*/

class surfaceRenewal
:
    public enhancementModel
{
public:

    //- Runtime type information
    TypeName("surfaceRenewal");


    // Constructors

        //- Construct from the dictionary of the model
        surfaceRenewal(const dictionary& dict);


    //- Destructor
    virtual ~surfaceRenewal();


    // Member Functions

        //- The enhancement factor of a Hatta number
        virtual scalar E(const scalar Ha) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace enhancementModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
