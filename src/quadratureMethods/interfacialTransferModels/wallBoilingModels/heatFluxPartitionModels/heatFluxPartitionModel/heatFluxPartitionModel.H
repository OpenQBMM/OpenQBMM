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
    Foam::interfacialTransfer::heatFluxPartitionModel

Description
    Base class of the partition of the heat flux of a boiling wall, for the
    wallBoiling boundary condition: convection to the liquid, quenching,
    evaporation, and convection to the vapour where the wall is dry. A
    model gives the share of the wet wall a bubble influences, the
    quenching coefficient, the share of the wall whose bubbles evaporate,
    and the residual: the partition at the wall temperature T less the
    flux \f$q_w\f$.

    The share of the wall the liquid wets is, after Lavieville, a function
    of the volume fraction \f$\alpha\f$ of the liquid next to the wall:

    \f[
        f_L =
        \left\{ \begin{array}{ll}
            1 - 0.5 \exp(-20 (\alpha - 0.2)) & \alpha \ge 0.2 \\
            0.5 (\alpha/0.2)^4               & \alpha < 0.2
        \end{array} \right.
    \f]

    The partition of the liquid acts on \f$f_L\f$; the dry share convects
    to the vapour of the cell, \f$(1 - f_L) h_G (T - T_G)\f$. The wall
    temperature is the root of the residual, found by bisection between
    the saturation temperature and the temperature at which the wall
    carries the flux without boiling.

Usage
    \verbatim
    partition
    {
        type            KurulPodowski;
    }
    \endverbatim

See also
    Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski

SourceFiles
    heatFluxPartitionModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_heatFluxPartitionModel_H
#define interfacialTransfer_heatFluxPartitionModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "volFields.H"
#include "nucleationSiteDensityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                   Class heatFluxPartitionModel Declaration
\*---------------------------------------------------------------------------*/

class heatFluxPartitionModel
{
public:

    //- Runtime type information
    TypeName("heatFluxPartitionModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            heatFluxPartitionModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        heatFluxPartitionModel(const dictionary& dict);


    //- Destructor
    virtual ~heatFluxPartitionModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<heatFluxPartitionModel> New(const dictionary& dict);


    // Member Functions

        //- The share of the wall the liquid wets, after Lavieville, from
        //  the volume fraction alpha of the liquid next to it
        static tmp<volScalarField> wettedShare(const volScalarField& alpha);

        //- The share of the wet wall a bubble influences, from the Jakob
        //  number Ja of the subcooling of the liquid
        virtual scalar influenceArea(const scalar Ja) const = 0;

        //- The quenching coefficient [W/m^2/K], from the conductivity,
        //  density and heat capacity of the liquid and the departure
        //  frequency f
        virtual scalar quenchingCoefficient
        (
            const scalar kappaL,
            const scalar rhoL,
            const scalar CpL,
            const scalar f
        ) const = 0;

        //- The partition at the wall temperature T less the flux qw
        //  [W/m^2], negative where the wall at T carries less than qw;
        //  the arguments as in the Description of the model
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
        ) const = 0;

        //- The share of the wall whose bubbles evaporate, at N sites per
        //  unit area
        virtual scalar evaporationArea
        (
            const scalar N,
            const scalar d,
            const scalar Al
        ) const = 0;

        //- The wall temperature at which the partition carries qw, by
        //  bisection above Tsat, Tupper the temperature at which the wall
        //  carries qw without boiling; the site density from sites
        scalar wallTemperature
        (
            const nucleationSiteDensityModel& sites,
            const scalar Tsat,
            const scalar Tupper,
            const scalar d,
            const scalar Al,
            const scalar hc,
            const scalar hq,
            const scalar Tc,
            const scalar rhoL,
            const scalar rhoV,
            const scalar sigma,
            const scalar f,
            const scalar L,
            const scalar qw,
            const scalar fL,
            const scalar hG,
            const scalar TG
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
