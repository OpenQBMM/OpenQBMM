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
    Foam::interfacialCoefficients

Description
    The forces between every node of the bubbles and the liquid, from the
    blended models of phaseProperties (drag, virtualMass,
    turbulentDispersion, fluidMediatedStress, lift, wallLubrication,
    pseudoTurbulence and bubblePressure), evaluated per node at the state of
    the iteration:

    - Kd, the drag coefficient per unit volume, and Kt, its tangent in the
      velocity of the node,
      \f[
          K_t = K_d \left( 1 + \frac{d \ln K_d}{d \ln |U_r|} \right),
      \f]
      so that a drag that grows with the slip \f$ U_r \f$ does not
      overshoot it between iterations; KdL, the same drag on the row of
      the liquid;
    - Vm, the virtual mass coefficient per unit volume;
    - D, the turbulent dispersion coefficient, down the gradient of the
      volume fraction of all the bubbles;
    - F, the lift and wall lubrication, taken explicitly;

    and their sums over the nodes, which the liquid receives. A drag
    coefficient floored at a residual fraction is floored only on the row
    of that phase, so that an absent phase exerts no force.

    The fluid-mediated stress is \f$ P = G(\alpha_G) S \f$, S the mean over
    the nodes, by fraction, of the coefficient of the model on the slip of
    each node; G carries the share of the blend of the bubbles in the
    liquid. The bubble pressure, optional, is \f$ \alpha P = G(\alpha) S \f$
    per unit effective mass, S the square of the velocity scale of the
    model, evaluated on the phase as a whole. The pseudo-turbulence (kPT,
    RPT and the diffusivities of the liquid) is summed over the nodes.

Note
    A model of the fluid-mediated stress of the bubbles in the liquid is
    required (none is accepted), as it makes the equations hyperbolic. A
    model of the virtual mass is required. The pseudo-turbulence and the
    bubble pressure are given for the bubbles in the liquid alone.

SourceFiles
    interfacialCoefficients.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialCoefficients_H
#define interfacialCoefficients_H

#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "blendedInterfacialModels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class interfacialCoefficients Declaration
\*---------------------------------------------------------------------------*/

class interfacialCoefficients
{
    // Private data

        //- The bubbles
        const dispersedPhase& bubbles_;

        //- The liquid
        continuousPhase& liquid_;

        //- The diameter of the liquid where it is dispersed in the gas
        const volScalarField& dLiquid_;


        // The models

            //- Drag
            const interfacialTransfer::blendedDrag drag_;

            //- Virtual mass
            const interfacialTransfer::blendedVirtualMass virtualMass_;

            //- Turbulent dispersion
            const interfacialTransfer::blendedTurbulentDispersion
                turbulentDispersion_;

            //- The pseudo-turbulence of the liquid around the bubbles, the
            //  fluctuations of its velocity their wakes make, laminar or
            //  not: the model of the gas in the liquid alone
            const interfacialTransfer::blendedPseudoTurbulence
                pseudoTurbulence_;

            //- The fluid-mediated stress, the stress the bubbles exert on
            //  one another through the liquid
            const interfacialTransfer::blendedFluidMediatedStress
                fluidMediatedStress_;

            //- Lift
            const interfacialTransfer::blendedLift lift_;

            //- Wall lubrication
            const interfacialTransfer::blendedWallLubrication
                wallLubrication_;

            //- The bubble pressure of the bubbles in the liquid: the model
            //  of the gas in the liquid alone, with its share of the blend
            const interfacialTransfer::blendedBubblePressure
                bubblePressureModel_;


        // The coefficients of the iteration, per node

            //- The drag coefficients
            PtrList<volScalarField> Kds_;

            //- The drag coefficients on the liquid's row: of the bubbles on
            //  their own fraction, unfloored, and of the liquid's drops on
            //  theirs floored at the residual fraction
            PtrList<volScalarField> KdLs_;

            //- The tangents of the drag in the velocities of the nodes
            PtrList<volScalarField> Kts_;

            //- The virtual mass coefficients
            PtrList<volScalarField> Vms_;

            //- The turbulent dispersion coefficients
            PtrList<volScalarField> Ds_;

            //- S, the fluid-mediated stress per unit of G(alpha_G): the mean
            //  over the nodes by their fractions of the coefficient of the
            //  model of the bubbles in the liquid
            volScalarField Spfp_;

            //- G(alpha_G) of the fluid-mediated stress
            volScalarField GAlpha_;

            //- Its derivative G'(alpha_G)
            volScalarField dGAlpha_;

            //- The share of the blend of the fluid-mediated stress
            volScalarField stressShare_;

            //- One in the cells whose gas is bubbles on every side; nil in a
            //  cell of free gas (at or above the packing limit of the bubble
            //  pressure) and in the cells next to one, which the surface cuts
            volScalarField closureShare_;

            //- One in the cells the free surface cuts: below the packing
            //  limit with a cell of free gas around one of their points
            volScalarField surfaceCut_;

            //- The least volume fraction of the bubbles among the cells
            //  around every cell: in a cell the surface cuts, the fraction
            //  of the bubbles on the side of the liquid
            volScalarField alphaBubblySide_;

            //- The explicit forces
            PtrList<volVectorField> Fs_;

            //- The sum of the drag coefficients
            volScalarField KdSum_;

            //- The sum of the drag coefficients on the liquid's row
            volScalarField KdLSum_;

            //- The sum of the virtual mass coefficients
            volScalarField VmSum_;

            //- The sum of the explicit forces
            volVectorField FSum_;


        // The pseudo-turbulence of the liquid, summed over the nodes

            //- Its kinetic energy per unit mass
            volScalarField kPT_;

            //- Its Reynolds stress per unit mass
            volSymmTensorField RPT_;


        //- The bubble pressure per unit effective mass of the bubbles
        //  [m^2/s^2] at the last correction, with its share of the blend
        volScalarField bubblePressure_;

        //- G(alpha) of the bubble pressure, alpha P = G(alpha) S, with
        //  its share of the blend
        volScalarField bubblePressureG_;

        //- Its derivative G'(alpha), with the share
        volScalarField bubblePressureDG_;

        //- S, the square of the velocity scale of the bubble pressure: the
        //  slip of the phase or the terminal slip of the bubbles
        volScalarField bubblePressureS_;

        //- The share of the blend of the bubble pressure
        volScalarField bubblePressureShare_;


public:

    // Constructors

        //- Construct from the phase properties and the phases
        interfacialCoefficients
        (
            const dictionary& phaseProperties,
            const wordList& phaseNames,
            const dispersedPhase& bubbles,
            continuousPhase& liquid,
            const volScalarField& dLiquid
        );

        //- No copy construct
        interfacialCoefficients(const interfacialCoefficients&) = delete;

        //- No copy assignment
        void operator=(const interfacialCoefficients&) = delete;


    //- Destructor
    ~interfacialCoefficients() = default;


    // Member Functions

        //- Compute the coefficients at the state of the present iteration
        void correct();

        //- Evaluate the bubble pressure on the present state of the phase,
        //  where a model other than none is given
        void correctBubblePressure();


        // Access

            //- The drag models
            const interfacialTransfer::blendedDrag& drag() const
            {
                return drag_;
            }

            //- The virtual mass models
            const interfacialTransfer::blendedVirtualMass& virtualMass() const
            {
                return virtualMass_;
            }

            //- The turbulent dispersion models
            const interfacialTransfer::blendedTurbulentDispersion&
            turbulentDispersion() const
            {
                return turbulentDispersion_;
            }

            //- The pseudo-turbulence models
            const interfacialTransfer::blendedPseudoTurbulence&
            pseudoTurbulence() const
            {
                return pseudoTurbulence_;
            }

            //- The fluid-mediated stress models
            const interfacialTransfer::blendedFluidMediatedStress&
            fluidMediatedStress() const
            {
                return fluidMediatedStress_;
            }

            //- The lift models
            const interfacialTransfer::blendedLift& lift() const
            {
                return lift_;
            }

            //- The wall lubrication models
            const interfacialTransfer::blendedWallLubrication&
            wallLubrication() const
            {
                return wallLubrication_;
            }

            //- The bubble pressure models
            const interfacialTransfer::blendedBubblePressure&
            bubblePressureModel() const
            {
                return bubblePressureModel_;
            }

            //- Whether a model of the bubble pressure other than none is
            //  given
            bool hasBubblePressure() const;

            //- The bubble pressure per unit effective mass of the bubbles
            //  [m^2/s^2], of the last correctBubblePressure
            const volScalarField& bubblePressure() const
            {
                return bubblePressure_;
            }

            //- G(alpha) of the bubble pressure, alpha P = G(alpha) S
            const volScalarField& bubblePressureG() const
            {
                return bubblePressureG_;
            }

            //- Its derivative G'(alpha)
            const volScalarField& bubblePressureDG() const
            {
                return bubblePressureDG_;
            }

            //- S of the bubble pressure, the square of its velocity scale:
            //  the slip of the phase or the terminal slip of the bubbles
            const volScalarField& bubblePressureS() const
            {
                return bubblePressureS_;
            }

            //- The share of the blend of the bubble pressure, which G and G'
            //  carry
            const volScalarField& bubblePressureShare() const
            {
                return bubblePressureShare_;
            }

            //- Whether a model of the liquid dispersed in the gas is given
            //  in any of the lists of the momentum
            bool liquidDispersed() const;

            //- The drag coefficient of a node
            const volScalarField& Kd(const label nodei) const
            {
                return Kds_[nodei];
            }

            //- The tangent of the drag of a node in its velocity
            const volScalarField& Kt(const label nodei) const
            {
                return Kts_[nodei];
            }

            //- The virtual mass coefficient of a node
            const volScalarField& Vm(const label nodei) const
            {
                return Vms_[nodei];
            }

            //- The dispersion coefficient of a node
            const volScalarField& D(const label nodei) const
            {
                return Ds_[nodei];
            }

            //- The fluid-mediated stress of the bubbles per unit of
            //  G(alpha_G)
            const volScalarField& Spfp() const
            {
                return Spfp_;
            }

            //- G(alpha_G) of the fluid-mediated stress
            const volScalarField& GAlpha() const
            {
                return GAlpha_;
            }

            //- G'(alpha_G) of the fluid-mediated stress
            const volScalarField& dGAlpha() const
            {
                return dGAlpha_;
            }

            //- Whether the bubble pressure has a packing limit, above which
            //  the gas is the phase itself
            bool packingRegime() const;

            //- Set closureShare from the volume fraction of the bubbles
            void correctClosureShare();

            //- The volume fraction of the bubbles their models read: that
            //  of the cell, and in a cell the surface cuts that of the
            //  side of the liquid
            tmp<volScalarField> bubblyAlpha() const;

            //- The share of the blend of the fluid-mediated stress
            const volScalarField& stressShare() const
            {
                return stressShare_;
            }

            //- The explicit forces on a node
            const volVectorField& F(const label nodei) const
            {
                return Fs_[nodei];
            }

            //- The sum of the drag coefficients
            const volScalarField& KdSum() const
            {
                return KdSum_;
            }

            //- The drag coefficient of a node on the liquid's row
            const volScalarField& KdL(const label nodei) const
            {
                return KdLs_[nodei];
            }

            //- The sum of the drag coefficients on the liquid's row
            const volScalarField& KdLSum() const
            {
                return KdLSum_;
            }

            //- The sum of the virtual mass coefficients
            const volScalarField& VmSum() const
            {
                return VmSum_;
            }

            //- The sum of the explicit forces
            const volVectorField& FSum() const
            {
                return FSum_;
            }

            //- The pseudo-turbulent kinetic energy of the liquid
            const volScalarField& kPT() const
            {
                return kPT_;
            }

            //- The pseudo-turbulent Reynolds stress of the liquid
            const volSymmTensorField& RPT() const
            {
                return RPT_;
            }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
