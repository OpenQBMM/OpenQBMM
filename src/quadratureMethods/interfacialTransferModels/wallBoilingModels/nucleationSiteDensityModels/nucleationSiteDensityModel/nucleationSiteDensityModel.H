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
    Foam::interfacialTransfer::nucleationSiteDensityModel

Description
    Base class of the number of nucleation sites per unit area of a heated
    wall at which bubbles of vapour form, for wall boiling. A model gives
    the site density [1/m^2] from the superheat of the wall over the
    saturation temperature, \f$T_w - T_{sat}\f$, zero below saturation.

Usage
    \verbatim
    siteDensity
    {
        type            LemmertChawla;
        ...
    }
    \endverbatim

SourceFiles
    nucleationSiteDensityModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_nucleationSiteDensityModel_H
#define interfacialTransfer_nucleationSiteDensityModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                 Class nucleationSiteDensityModel Declaration                
\*---------------------------------------------------------------------------*/

class nucleationSiteDensityModel
{
public:

    //- Runtime type information
    TypeName("nucleationSiteDensityModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            nucleationSiteDensityModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        nucleationSiteDensityModel(const dictionary& dict);


    //- Destructor
    virtual ~nucleationSiteDensityModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<nucleationSiteDensityModel> New(const dictionary& dict);


    // Member Functions

        //- Sites per unit area [1/m^2] at the wall temperature Tw and the
        //  saturation temperature Tsat [K], with the densities [kg/m^3],
        //  the surface tension [N/m] and the latent heat [J/kg]
        virtual scalar N
        (
            const scalar Tw,
            const scalar Tsat,
            const scalar rhoL,
            const scalar rhoV,
            const scalar sigma,
            const scalar L
        ) const = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
