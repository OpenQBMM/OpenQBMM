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
    Foam::bubbleSystem

Description
    The liquid and the polydisperse gas of bubbles of kineticBubbleFoam on
    one mixture pressure equation. The system owns the two phases
    (continuousPhase, dispersedPhase), the forces between every node and the
    liquid (interfacialCoefficients), the pressure p, p_rgh = p - rho gh,
    the density of the mixture rho and its flux phiMix. Its methods are the
    step of the solver, in this order: prepareStep, the transport of the
    moments and of the mass of the liquid on the fluxes of the step before;
    in the PIMPLE loop correctCoefficients, liquidMomentum, nodeMomenta and
    solvePressure; completeStep, coalescence and breakup; deriveLiquid and
    correctOutflowRate.

    Every phase is one of a multifluid model. The momentum equation of a
    node carries its drag and virtual mass, the stress of the liquid, the
    lift and the wall lubrication, its inertia taken on the change of its
    velocity since the transport, UT_i. The pressure gradient, the buoyancy,
    the dispersion, the fluid-mediated stress, the bubble pressure and
    ddtCorr are face terms of the volume flux of the node, which has one
    flux on each side of every face, blended to one where the bubbles are
    the phase itself. The bubble pressure is explicit with the step bounded
    by bubblePressureCoNum, or implicit in the holdup
    (implicitBubblePressure). The pressure equation conserves the volume of
    the mixture but for the compressibility of each phase, and is solved
    again until the flux of the mixture it counts is the one the transport
    carries. A reference cell sets the level of the pressure where nothing
    else does. The gas is compressible, its size coordinate the mass. The
    volume deficit
    \f[
        \delta = 1 - \alpha_G - \frac{M_L}{\rho_L},
    \f]
    with \f$ M_L \f$ the transported mass of the liquid, is an explicit
    source of the pressure equation of the next step; the response of the
    phase change (dmdtdp) and, where the bubbles carry their enthalpy, the
    volume of the work of the pressure,
    \f$ \sum_i k_i \alpha_i \beta_i/(\rho_i C_{p,i}) \f$, with \f$ k_i \f$
    the share of the heating node i kept and \f$ \beta_i \f$ the thermal
    expansion of its gas, are implicit in it. A restart from a time holding
    phiMix keeps p_rgh as read.

Usage
    The controls of the step are read from the PIMPLE dictionary of
    system/fvSolution. An iteration that reaches its limit without
    converging warns of it.

    \table
        Property                | Description               | Required | Default
        implicitBubblePressure  | Holdup implicit in its pressure | no | no
        nImplicitBubblePressureCorrectors | Its correctors  | no       | 20
        implicitBubblePressureTolerance | Their tolerance   | no       | 1e-6
        nFluxSidePasses         | Most passes of the flux sides | no   | 8
        nTerminalSlipIterations | Most iterations of a terminal slip | no | 50
        terminalSlipTolerance   | Relative change of that slip | no    | 1e-6
    \endtable

SourceFiles
    bubbleSystem.C

\*---------------------------------------------------------------------------*/

#ifndef bubbleSystem_H
#define bubbleSystem_H

#include "IOdictionary.H"
#include "pimpleControl.H"
#include "uniformDimensionedFields.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "interfacialCoefficients.H"
#include "blendingMethod.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class bubbleSystem Declaration
\*---------------------------------------------------------------------------*/

class bubbleSystem
:
    public IOdictionary
{
    // Private data

        //- The mesh
        const fvMesh& mesh_;

        //- The names of the phases, the bubbles first
        const wordList phaseNames_;

        //- The liquid
        continuousPhase liquid_;

        //- The bubbles
        dispersedPhase bubbles_;

        //- Set by initialisePhases, which sets the liquid's volume fraction
        //  to what the bubbles leave before the fields built from it
        const bool phasesInitialised_;

        //- The number of nodes of the bubbles
        const label nNodes_;

        //- Gravity
        const uniformDimensionedVectorField& g_;

        //- The hydrostatic head, g & h, in the cells
        const volScalarField& gh_;

        //- The hydrostatic head on the faces
        const surfaceScalarField& ghf_;


        // The regimes of the bubbles

            //- The blending the fluxes follow, that of the forces between
            //  the phases: none where the gas is dispersed, whole where
            //  the liquid is
            autoPtr<interfacialTransfer::blendingMethod> fluxBlending_;

            //- The share of every cell on which the bubbles are the phase
            //  itself
            volScalarField singleShare_;

            //- Blend the fluxes of a node on the two sides of every face, by
            //  the share of each side's cell, to one flux where the gas is
            //  the phase itself
            void singleFluxBlend
            (
                const label nodei,
                surfaceScalarField& own,
                surfaceScalarField& nei
            ) const;

            //- The blending of the population balance, blending
            //  .populationBalance or the default one
            autoPtr<interfacialTransfer::blendingMethod> sourceBlending_;

            //- The share of every cell on which the bubbles coalesce and
            //  break up, that of the bubbles dispersed in the liquid,
            //  registered as sourceShare.\<bubbles\>
            volScalarField sourceShare_;


        //- Whether the run continues from a time it wrote, which holds
        //  phiMix: it decides phiMix_ and p_rgh_, the other fields being
        //  read where their files are
        const bool restart_;

        //- The volume flux of the mixture, the liquid and every node, as
        //  the last corrector balanced it [m^3/s]; written, its file marking
        //  a time a restart continues from
        surfaceScalarField phiMix_;

        //- Whether outflowRate_ measures the fluxes of a step, set by
        //  correctOutflowRate or read on a restart; false at a fresh
        //  start, where the rate is zero
        bool outflowRateSet_;

        //- The largest rate at which the fluxes that carry the volume
        //  fractions empty a cell, per unit of what it holds [1/s];
        //  written and read on a restart
        volScalarField outflowRate_;

        //- The factor on the step up to which the transport of the bubbles
        //  is realizable, measured on the last transport of the step;
        //  written to \<time\>/uniform/bubbleTransport and read on a restart
        scalar realizableDeltaTFactor_;

        //- Whether a step or a restart gave realizableDeltaTFactor_;
        //  otherwise the factor is the scheme's own
        bool realizableDeltaTFactorSet_;

        //- The diameter of the liquid where it is dispersed in the gas
        const volScalarField dLiquid_;

        //- The forces between every node and the liquid
        interfacialCoefficients coefficients_;

        //- The pressure, the thermos'
        volScalarField& p_;

        //- The floor of the pressure
        const dimensionedScalar pMin_;

        //- The pressure less the hydrostatic one of the mixture
        volScalarField p_rgh_;

        //- The reference cell of the pressure, where no boundary gives it
        //  and nothing in its equation answers to its level
        label pRefCell_;

        //- The reference value of the pressure
        scalar pRefValue_;

        //- The density of the mixture, which the hydrostatic pressure is
        //  taken on
        volScalarField rho_;

        //- The mass the liquid received from the gas per unit volume and
        //  time over the last step, every exchange summed [kg/m^3/s]:
        //  written where the liquid has an interface composition, not read
        volScalarField dmdt_;

        //- The derivative of that mass with respect to the pressure, where
        //  the phase change follows the pressure, carried implicitly by the
        //  pressure equation of the next step; written and read on a restart
        volScalarField dmdtdp_;

        //- Per node, where the bubbles carry their enthalpy, the share of
        //  the heating by the work of the pressure the node keeps through
        //  the exchanges of a step: one at a fresh start; read on a restart
        PtrList<volScalarField> pressureWorkShares_;

        //- The volume deficit, 1 - alpha_G - alphaRho_L/rho_L at the end of
        //  the step, every source of the gas done: an explicit source of
        //  the pressure equation of the next step; rebuilt on a restart
        volScalarField volumeDeficit_;


        // Per node, the state of the step

            //- The velocities after transport, the reference of the
            //  inertia of the nodes over the step
            PtrList<volVectorField> UTs_;

            //- The reference velocity of the liquid's inertia: below
            //  residualAlpha the gas's velocity plus the terminal slip of
            //  the drops, the old velocity elsewhere
            autoPtr<volVectorField> ULResolvedPtr_;

            //- The flux of the node on the owner side of every face at the
            //  last corrector, the one the pressure balanced
            PtrList<surfaceScalarField> phiLastOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> phiLastNeis_;

            //- The part of the flux of the node on the owner side of every
            //  face at the end of the last step that the flux of its velocity
            //  does not give, for ddtCorr; written and read on a restart
            PtrList<surfaceScalarField> phiOldOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> phiOldNeis_;

            //- On the faces of the boundary that is not coupled, what the
            //  drag added to the flux of the predictor of the node at the
            //  end of the last step; written and read on a restart
            PtrList<surfaceScalarField> phiDragOldOwns_;


        // Per node, what the momentum predictor leaves to the pressure
        // equation

            //- The velocity without the pressure gradient and the buoyancy
            PtrList<volVectorField> HbyAs_;

            //- The inverse of the diagonal of the equation of the node
            PtrList<volScalarField> rAUs_;

            //- The response of the flux of the node to the pressure on the
            //  owner side of every face, alpha rAU of the owner
            PtrList<surfaceScalarField> alpharAUfOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> alpharAUfNeis_;

            //- The flux the dispersion, the fluid-mediated stress and the
            //  bubble pressure give the node on the owner side of every face
            PtrList<surfaceScalarField> phiFOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> phiFNeis_;

            //- What the drag adds to the flux of the predictor of the node
            //  on the owner side of every face, the flux of the liquid less
            //  that of its cell velocity times the node's drag mobility
            PtrList<surfaceScalarField> phiDragOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> phiDragNeis_;

            //- On the faces of the boundary that is not coupled, what the
            //  drag adds to the flux of the predictor of the node plus the
            //  inertia on its history
            PtrList<surfaceScalarField> phiFaceOwns_;

            //- The normal gradient of the volume fraction of all the
            //  bubbles times the face area, which the dispersion of every
            //  node acts down
            autoPtr<surfaceScalarField> snGradAlphaPtr_;

            //- The normal gradient of the fraction of all the bubbles the
            //  fluid-mediated stress acts down, nil on the boundaries that
            //  are not coupled, times the face area
            autoPtr<surfaceScalarField> snGradAlphaStressPtr_;

            //- The fraction of all the bubbles a face divides the
            //  fluid-mediated stress by: the mean of its two sides weighted
            //  by their fractions, floored at residualAlpha
            autoPtr<surfaceScalarField> alphaStressPtr_;

            //- The normal gradient of the fluid-mediated stress of the
            //  bubbles per unit of G(alpha_G), times the face area
            autoPtr<surfaceScalarField> snGradSpfpPtr_;

            //- That stress on the faces, from the side holding more of the
            //  bubbles
            autoPtr<surfaceScalarField> SpfpDensePtr_;

            //- The share of the blend of the fluid-mediated stress on the
            //  faces, the smaller of the two sides
            autoPtr<surfaceScalarField> stressSharePtr_;

            //- Whether a corrector of the run has set the coefficients of
            //  the bubble pressure
            bool bubblePressureSet_;

            //- The bubble pressure in the flux of every node on the owner
            //  side of every face, as nodeMomenta last added it
            //  (implicitBubblePressure)
            PtrList<surfaceScalarField> pbOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> pbNeis_;

            //- The flux of every node on the owner side of every face that
            //  the last transport carried (implicitBubblePressure)
            PtrList<surfaceScalarField> transportedOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> transportedNeis_;

            //- The bubble pressure in the fluxes the last transport carried,
            //  on the owner side, as the pressure equation realized it
            PtrList<surfaceScalarField> transportedPbOwns_;

            //- The same on the neighbour side
            PtrList<surfaceScalarField> transportedPbNeis_;

            //- The part of a force on the gas alone that moves the gas at a
            //  fixed volume flux of the mixture, the response of the liquid
            //  over that of the mixture, of the last pressure equation
            autoPtr<surfaceScalarField> gasForceSharePtr_;

            //- The inertia of the mixture per unit volume, the diagonals of
            //  the momentum equations of the phases summed, by which the two
            //  half-cells of a face share its dynamic pressure drop
            autoPtr<volScalarField> inertiaPtr_;


        // The momentum equation of the liquid of the iteration

            //- The equation
            autoPtr<fvVectorMatrix> ULEqnPtr_;

            //- The drag of the nodes in it at their velocities, per unit
            //  volume, sum_i K_i U_i
            autoPtr<volVectorField> nodeDragPtr_;

            //- The continuity error of the liquid, ddt(alpha rho) +
            //  div(alphaRhoPhi), for the compressibility of the pressure
            //  equation
            autoPtr<volScalarField> contErrLPtr_;


    // Private Member Functions

        //- Compute the volume deficit, one less the fraction of the gas
        //  less the mass of the liquid at its density
        void correctVolumeDeficit();

        //- Compute the reference velocity of the liquid where its fraction
        //  is below residualAlpha
        void resolveLiquidVelocity();

        //- Set the patches the bubbles enter through and the volume
        //  fraction of the liquid, before the fields built from them;
        //  returns true
        bool initialisePhases();

        //- Compute the share of every cell on which the bubbles are the
        //  phase itself and the share on which they coalesce and break up
        void correctSingleShare();

        //- Set the velocity after transport of every node, where it
        //  carries less than resolvedShare of the bubbles of its cell, to
        //  that of its bubbles in the liquid
        void resolveVelocities();

        //- The coefficient of snGrad(alpha) |Sf| in the volume flux of the
        //  gas the bubble pressure makes, times the part of it the pressure
        //  equation realizes [m^2/s]; nil on the boundary that is not coupled
        tmp<surfaceScalarField> bubblePressureCoefficient
        (
            const PtrList<surfaceScalarField>& cOwns,
            const PtrList<surfaceScalarField>& cNeis,
            const surfaceScalarField& SDense
        );

        //- The normal gradient of the holdup times the face area that the
        //  bubble pressure acts on, from the holdup of the last transport
        //  without it, diffused implicitly by its face coefficient
        tmp<surfaceScalarField> implicitBubblePressureGradient
        (
            const PtrList<surfaceScalarField>& cOwns,
            const PtrList<surfaceScalarField>& cNeis,
            const surfaceScalarField& SDense
        );

        //- The share of the owner side of every face in the face value of
        //  a quantity of the liquid: its fraction on that side over its
        //  fraction on the two, one half where neither side holds any
        tmp<surfaceScalarField> liquidPresenceShare() const;

        //- The value of a cell field on the owner and the neighbour side of
        //  every face, the cell across on a coupled patch, and on the
        //  boundary that is not coupled the cell next to it and the patch
        void sideValues
        (
            const volScalarField& f,
            surfaceScalarField& own,
            surfaceScalarField& nei
        ) const;

        //- A face field of a node, named, zero
        tmp<surfaceScalarField> zeroFaceField
        (
            const word& name,
            const label nodei,
            const dimensionSet& dims
        ) const;

        //- Zero a face field on the boundary that is not coupled
        void onInternalFaces(surfaceScalarField& f) const;

        //- Zero a face field on the patches of fixedFluxPressure
        void notOnFixedFluxPressure(surfaceScalarField& f) const;

        //- Report the flux the pressure counted for the bubbles against
        //  the one the transport carries, over all the faces
        void reportCountedFlux
        (
            const PtrList<surfaceScalarField>& counted,
            const PtrList<surfaceScalarField>& transported,
            const label nUnsettled
        ) const;

        //- No copy construct
        bubbleSystem(const bubbleSystem&) = delete;

        //- No copy assignment
        void operator=(const bubbleSystem&) = delete;


public:

    // Constructors

        //- Construct from the mesh, gravity and its head, and the solution
        //  dictionary that names the reference cell of the pressure
        bubbleSystem
        (
            const fvMesh& mesh,
            const uniformDimensionedVectorField& g,
            const volScalarField& gh,
            const surfaceScalarField& ghf,
            const dictionary& solutionDict
        );


    //- Destructor
    ~bubbleSystem() = default;


    // Member Functions

        // Access

            //- The mesh
            const fvMesh& mesh() const
            {
                return mesh_;
            }

            //- The names of the phases, the bubbles first
            const wordList& phaseNames() const
            {
                return phaseNames_;
            }

            //- The liquid
            const continuousPhase& liquid() const
            {
                return liquid_;
            }

            //- The liquid
            continuousPhase& liquid()
            {
                return liquid_;
            }

            //- The bubbles
            const dispersedPhase& bubbles() const
            {
                return bubbles_;
            }

            //- The bubbles
            dispersedPhase& bubbles()
            {
                return bubbles_;
            }

            //- The gravitational acceleration
            const uniformDimensionedVectorField& g() const
            {
                return g_;
            }

            //- The number of nodes of the bubbles
            label nNodes() const
            {
                return nNodes_;
            }

            //- The forces between the nodes and the liquid
            const interfacialCoefficients& coefficients() const
            {
                return coefficients_;
            }

            //- The diameter of the liquid where it is dispersed in the gas
            const volScalarField& dLiquid() const
            {
                return dLiquid_;
            }

            //- The pressure
            const volScalarField& p() const
            {
                return p_;
            }

            //- The pressure
            volScalarField& p()
            {
                return p_;
            }

            //- The pressure less the hydrostatic one of the mixture
            const volScalarField& p_rgh() const
            {
                return p_rgh_;
            }

            //- The density of the mixture
            const volScalarField& rho() const
            {
                return rho_;
            }

            //- The flux of the mixture
            const surfaceScalarField& phiMix() const
            {
                return phiMix_;
            }

            //- The outflow rate of the fluxes that carry the fractions
            const volScalarField& outflowRate() const
            {
                return outflowRate_;
            }

            //- Whether the outflow rate measures the fluxes of a step: false
            //  before the first step of a fresh start, where it is zero
            bool outflowRateSet() const
            {
                return outflowRateSet_;
            }

            //- The factor on the step up to which the transport of the
            //  bubbles is realizable, which the next step is set on: the
            //  one the last step left, read back on a restart
            scalar realizableDeltaTFactor() const;

            //- The Courant number of the bubble pressure, sqrt(G' S) in the
            //  measure of that of the transport; zero without a bubble
            //  pressure and before the first corrector of a run
            scalar bubblePressureCoNum() const;

            //- Whether the holdup the bubble pressure acts on is solved
            //  implicitly at every corrector (implicitBubblePressure in the
            //  PIMPLE dictionary)
            bool implicitBubblePressure() const;

            //- The mass the liquid received over the last step
            const volScalarField& dmdt() const
            {
                return dmdt_;
            }

            //- The mass the liquid received over the last step
            volScalarField& dmdt()
            {
                return dmdt_;
            }

            //- Its derivative with respect to the pressure
            const volScalarField& dmdtdp() const
            {
                return dmdtdp_;
            }

            //- Its derivative with respect to the pressure
            volScalarField& dmdtdp()
            {
                return dmdtdp_;
            }

            //- The share of the heating by the work of the pressure every
            //  node keeps through the exchanges of the step; empty where the
            //  bubbles carry no enthalpy
            PtrList<volScalarField>& pressureWorkShares()
            {
                return pressureWorkShares_;
            }

            //- The velocity of a node after the transport at the start of
            //  the step
            const volVectorField& UT(const label nodei) const
            {
                return UTs_[nodei];
            }

            //- The volume fraction of a node times the response of its
            //  momentum equation, on the owner side of every face
            const surfaceScalarField& alpharAUfOwn(const label nodei) const
            {
                return alpharAUfOwns_[nodei];
            }

            //- The same on the neighbour side
            const surfaceScalarField& alpharAUfNei(const label nodei) const
            {
                return alpharAUfNeis_[nodei];
            }

            //- The flux the dispersion, the fluid-mediated stress and the
            //  bubble pressure give a node on the owner side of every face
            const surfaceScalarField& phiFOwn(const label nodei) const
            {
                return phiFOwns_[nodei];
            }

            //- The same on the neighbour side
            const surfaceScalarField& phiFNei(const label nodei) const
            {
                return phiFNeis_[nodei];
            }


        // The step

            //- Transport the two phases at the start of the step and set
            //  the reference velocities of the nodes and the density of the
            //  mixture
            void prepareStep();

            //- Compute the coefficients of the forces between every node
            //  and the liquid at the state of the iteration
            void correctCoefficients();

            //- Assemble the momentum equation of the liquid
            void liquidMomentum();

            //- Assemble the momentum equations of the nodes as predictors,
            //  and the face terms of their fluxes, for the pressure equation
            void nodeMomenta();

            //- Solve the pressure equation of the mixture and correct the
            //  fluxes, the fractions and the velocities of every phase: one
            //  corrector
            void solvePressure(pimpleControl& pimple);

            //- After the loop: store the face histories of the nodes for
            //  the next step, rebuild the velocity moments from the
            //  velocities of the nodes and integrate the sources
            void completeStep();

            //- At the end of the step, every source of the gas done: set
            //  the volume fraction of the liquid to what the gas leaves and
            //  compute the volume deficit
            void deriveLiquid();

            //- The volume the two phases leave of the unit volume at the
            //  end of the step
            const volScalarField& volumeDeficit() const
            {
                return volumeDeficit_;
            }

            //- At the end of the step: compute the outflow rate and the
            //  factor on the step up to which the transport of the bubbles
            //  is realizable, on which the next step is set
            void correctOutflowRate();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
