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
    Foam::interfacialTransfer::bubbleNucleationModel

Description
    Base class of the nucleation of bubbles in a liquid supersaturated in a
    dissolved gas. A model gives the number J of nuclei per unit volume of
    the liquid and time at the supersaturation

    \f[
        S = \frac{c_L}{c^*}
    \f]

    the ratio of the concentration of the gas in the liquid to that in
    equilibrium at the pressure and temperature of the liquid. The diameter
    of the nuclei is either

    - fixed: the diameter d of the dictionary;
    - critical: the critical diameter of the classical theory of
      nucleation for a perfect gas, which a bubble must exceed to grow,

      \f[
          d^* = \frac{4 \sigma}{(S - 1) p}
      \f]

      bounded by the smallest and the largest diameter of the bubbles.

    The thermos of both phases must name the species of the nuclei alike,
    and the interface composition must give its solubility.

Usage
    \verbatim
    nucleation
    {
        type            supersaturation;
        species         CO2;
        diameter        fixed;      // or critical
        d               1e-4;       // fixed
        sigma           0.07;       // critical
        ...                         // the coefficients of the model
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        type     | Model of the rate, or none           | yes      |
        species  | Gas species of the nuclei            | yes      |
        diameter | fixed or critical                    | yes      |
        d        | Diameter of the nuclei [m]           | if fixed |
        sigma    | Surface tension [N/m]                | if critical |
    \endtable

    Without a nucleation dictionary, or with type none, the liquid forms no
    bubbles.

See also
    Foam::interfacialTransfer::bubbleNucleationModels::supersaturation
    Foam::interfacialTransfer::bubbleNucleationModels::classical

SourceFiles
    bubbleNucleationModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_bubbleNucleationModel_H
#define interfacialTransfer_bubbleNucleationModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                        Class bubbleNucleationModel Declaration
\*---------------------------------------------------------------------------*/

class bubbleNucleationModel
{
protected:

    // Protected data

        //- The species of the gas the nuclei are made of
        word species_;

        //- Whether the nuclei have the critical diameter, else a fixed one
        bool critical_;

        //- The fixed diameter [m]
        scalar d_;

        //- The surface tension, for the critical diameter [N/m]
        scalar sigma_;


public:

    //- Runtime type information
    TypeName("bubbleNucleationModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            bubbleNucleationModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        bubbleNucleationModel(const dictionary& dict);


    //- Destructor
    virtual ~bubbleNucleationModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<bubbleNucleationModel> New(const dictionary& dict);


    // Member Functions

        //- The species of the gas the nuclei are made of
        const word& species() const
        {
            return species_;
        }

        //- Whether the nuclei have the critical diameter
        bool critical() const
        {
            return critical_;
        }

        //- Number of nuclei per unit volume of liquid and time [1/m^3/s] at
        //  the supersaturation S, pressure p [Pa], temperature T [K], and
        //  concentration c [kg/m^3] of the species of molar mass W [kg/kmol]
        virtual scalar J
        (
            const scalar S,
            const scalar p,
            const scalar T,
            const scalar c,
            const scalar W
        ) const = 0;

        //- Diameter of the nuclei at the supersaturation S and pressure p,
        //  within [dMin, dMax]; clamped is set where the critical diameter
        //  lies outside them
        scalar diameter
        (
            const scalar S,
            const scalar p,
            const scalar dMin,
            const scalar dMax,
            bool& clamped
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
