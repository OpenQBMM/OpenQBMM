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
    Foam::wallBoilingFvPatchScalarField

Description
    Boiling of the liquid at a heated wall, after Kurul and Podowski (1991),
    as a boundary condition of the temperature of the liquid. The heat flux
    q of every face is partitioned at the wall temperature \f$ T_w \f$ that
    balances it,
    \f[
        q = f_L \left[ A_1 h_c (T_w - T_c) + A_2 h_q \max(T_w - T_c, 0)
          + A_{2e} \frac{d \rho_v f L}{6} \right]
          + (1 - f_L) h_G (T_w - T_G),
    \f]
    into conduction to the liquid, quenching, evaporation into the departing
    bubbles and, on the dry share of the face, convection to the vapour.
    Here \f$ f_L \f$ is the wetted share of the face (Lavieville),
    \f$ T_c \f$ and \f$ T_G \f$ the temperatures of the liquid and of the
    nodes, \f$ h_q \f$ the quenching coefficient (Del Valle and Kenning),
    d and f the departure diameter and frequency, \f$ \rho_v \f$ the vapour
    density at saturation and L the latent heat; the partition model gives
    \f$ A_1, A_2, A_{2e} \f$.

    The saturation temperature is \f$ T_{sat}(p/x_s) \f$ (Raoult's law).
    \f$ T_w \f$ is found by bisection and relaxed by relax; below
    saturation nothing boils. The heat enters the cell as sources, the
    departing bubbles as nuclei of diameter d; Tw is written and read on a
    restart.

    References
    \verbatim
        "On the modeling of multidimensional effects in boiling channels"
        N Kurul, M Z Podowski
        Proceedings of the 27th National Heat Transfer Conference,
        Minneapolis, 28-31 July 1991, Pages 30-40

        "On the modeling of wall heat flux partitioning in subcooled flow
        boiling"
        Z Wang, D Shaver, M Z Podowski
        Transactions of the American Nuclear Society
        Volume 114, Pages 881-882, 2016
    \endverbatim

Usage
    \verbatim
    heater
    {
        type                wallBoiling;
        q                   570000;     // W/m^2
        siteDensity         { type LemmertChawla; }
        departureDiameter   { type TolubinskiKostanchuk; }
        departureFrequency  { type Cole; }
        partition           { type KurulPodowski; }  // optional
        relax               0.5;                     // optional
    }
    \endverbatim

    \table
        Property           | Description                  | Required | Default
        q                  | Heat flux of the wall [W/m^2] | yes     |
        siteDensity        | Site density model           | yes      |
        departureDiameter  | Departure diameter model     | yes      |
        departureFrequency | Departure frequency model    | yes      |
        partition          | Partition model    | no  | KurulPodowski
        relax              | Relaxation of the wall temperature | no | 0.5
    \endtable

Note
    The departing bubbles condense where the liquid is subcooled only
    through the thermal phase change (evaporation type thermal).

SourceFiles
    wallBoilingFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef wallBoilingFvPatchScalarField_H
#define wallBoilingFvPatchScalarField_H

#include "zeroGradientFvPatchFields.H"
#include "nucleationSiteDensityModel.H"
#include "departureDiameterModel.H"
#include "departureFrequencyModel.H"
#include "heatFluxPartitionModel.H"
#include "vapourPressureModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class wallBoilingFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class wallBoilingFvPatchScalarField
:
    public zeroGradientFvPatchScalarField
{
    typedef wallBoilingFvPatchScalarField this_bctype;
    typedef zeroGradientFvPatchScalarField parent_bctype;


    // Private Data

        //- Heat flux of the wall [W/m^2]
        scalar q_;

        //- Relaxation factor of the wall temperature from step to step
        scalar relax_;

        //- Dictionary of the site density model, kept to be written
        dictionary siteDensityDict_;

        //- Dictionary of the departure diameter model
        dictionary departureDiameterDict_;

        //- Dictionary of the departure frequency model
        dictionary departureFrequencyDict_;

        //- Dictionary of the partition model
        dictionary partitionDict_;

        //- Nucleation site density model
        autoPtr<interfacialTransfer::nucleationSiteDensityModel> siteDensity_;

        //- Departure diameter model
        autoPtr<interfacialTransfer::departureDiameterModel>
            departureDiameter_;

        //- Departure frequency model
        autoPtr<interfacialTransfer::departureFrequencyModel>
            departureFrequency_;

        //- Heat flux partition model. The models are null where the
        //  condition is constructed without its dictionary
        autoPtr<interfacialTransfer::heatFluxPartitionModel> partition_;

        //- Wall temperature of every face [K], the state of the condition
        scalarField Tw_;


        // What the last correct() produced, per face

            //- Heat flux of the face [W], q A_f
            scalarField qWall_;

            //- Heat the liquid receives per unit volume of the cell
            //  [W/m^3], the flux less the convection to the vapour
            scalarField qLiquid_;

            //- Heat the vapour receives per unit volume of the cell
            //  [W/m^3], (1 - f_L) h_G (T_w - T_G) A_f/V_c
            scalarField qVapour_;

            //- Heat the vapour receives on the face [W]
            scalarField qVapourFace_;

            //- Number of bubbles that leave the face per unit volume of the
            //  cell and time [1/m^3/s], zero where nothing boils
            scalarField N_;

            //- Their mass per unit volume of the cell and time [kg/m^3/s]
            scalarField G_;

            //- Mass of one bubble [kg]
            scalarField m_;

            //- Their sensible enthalpy at saturation [J/kg]
            scalarField h_;

            //- Latent heat they take from the face [W]
            scalarField qEvaporation_;

            //- Superheat of the wall over saturation [K] where it boils
            scalarField superheat_;


    // Private Member Functions

        //- Size the per-face results to the patch and zero them
        void resetResults();


public:

    //- Runtime type information
    TypeName("wallBoiling");


    // Constructors

        //- Construct from patch and internal field
        wallBoilingFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        wallBoilingFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given wallBoilingFvPatchScalarField
        //  onto a new patch
        wallBoilingFvPatchScalarField
        (
            const wallBoilingFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        wallBoilingFvPatchScalarField
        (
            const wallBoilingFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new wallBoilingFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        //- Indices of the patches of the field that carry this condition,
        //  in ascending order
        static labelList patches(const volScalarField& T);


        // Access

            //- Heat flux of the wall [W/m^2]
            scalar q() const
            {
                return q_;
            }

            //- Wall temperature of every face [K]
            const scalarField& Tw() const
            {
                return Tw_;
            }

            //- Heat flux of every face [W]
            const scalarField& qWall() const
            {
                return qWall_;
            }

            //- Heat the liquid receives per unit volume of the cell [W/m^3]
            const scalarField& qLiquid() const
            {
                return qLiquid_;
            }

            //- Heat the vapour receives per unit volume of the cell [W/m^3]
            const scalarField& qVapour() const
            {
                return qVapour_;
            }

            //- Heat the vapour receives on every face [W]
            const scalarField& qVapourFace() const
            {
                return qVapourFace_;
            }

            //- Number of bubbles that leave every face per unit volume of
            //  the cell and time [1/m^3/s]
            const scalarField& N() const
            {
                return N_;
            }

            //- Their mass per unit volume of the cell and time [kg/m^3/s]
            const scalarField& G() const
            {
                return G_;
            }

            //- Mass of one bubble [kg]
            const scalarField& m() const
            {
                return m_;
            }

            //- Their sensible enthalpy [J/kg]
            const scalarField& h() const
            {
                return h_;
            }

            //- Latent heat they take from every face [W]
            const scalarField& qEvaporation() const
            {
                return qEvaporation_;
            }

            //- Superheat of the wall where it boils [K]
            const scalarField& superheat() const
            {
                return superheat_;
            }


        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchScalarField&, const labelList&);


        // Evaluation functions

            //- Partition the flux of every face at the state of the step,
            //  relax the wall temperatures and set the per-face results.
            //  Called by the solver, not by the evaluation of the field.
            void correct
            (
                // Vapour pressure of the solvent, which gives the saturation
                // temperature of the solution at the pressure of the cell
                const interfacialTransfer::vapourPressureModel& vapourPressure,
                // Index of the vapour among the species of the gas
                const label vapourSpecies,
                // Heat of formation of the vapour less the solvent's [J/kg]
                const scalar dHcVapour,
                // Mole fraction of the solvent in the liquid
                const volScalarField& xs,
                // Heat capacity of the liquid
                const volScalarField& CpL,
                // Share of the wall the liquid wets
                const volScalarField& wettedShare,
                // Mass of liquid per unit volume the other phase changes of
                // the step leave the cell, the bound of the bubbles' mass
                const volScalarField& liquidLeft
            );


        //- Write
        virtual void write(Ostream&) const;


    // Member Operators

        //- Inherit assignment
        using parent_bctype::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
