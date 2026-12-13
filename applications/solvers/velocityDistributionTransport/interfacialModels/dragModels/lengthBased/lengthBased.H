/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
2017-05-18 Jeff Heylmun:    Added support of polydisperse phase models
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::vdf::dragModels::lengthBased

Description
    Drag of particles with a relaxation time proportional to the square of
    the diameter:
    \f[
        K = \frac{4 C \rho_d}{d^2}
    \f]
    where \f$ \rho_d \f$ and d are the density and the diameter of the
    dispersed phase and C the keyword C [m^2/s]. The drag coefficient CdRe
    is not defined.

SourceFiles
    lengthBased.C

\*---------------------------------------------------------------------------*/

#ifndef lengthBased_H
#define lengthBased_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace vdf
{

class phasePair;

namespace dragModels
{

/*---------------------------------------------------------------------------*\
                           Class lengthBased Declaration
\*---------------------------------------------------------------------------*/

class lengthBased
:
    public dragModel
{
    // Private data

        //- Coefficient C [m^2/s]
        const dimensionedScalar C_;


public:

    //- Runtime type information
    TypeName("lengthBased");


    // Constructors

        //- Construct from components
        lengthBased
        (
            const dictionary& dict,
            const phasePair& pair,
            const bool registerObject
        );


    //- Destructor
    virtual ~lengthBased();


    // Member Functions

        //- Drag coefficient
        virtual tmp<volScalarField> CdRe(const label, const label) const;

        //- The drag function used in the momentum equation
        virtual tmp<volScalarField> Ki(const label, const label) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace dragModels
} // End namespace vdf
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
