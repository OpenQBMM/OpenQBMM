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
    Foam::continuousPhase

Description
    The continuous phase of kineticBubbleFoam, the liquid, of volume
    fraction \f$ \alpha_L = 1 - \alpha_G \f$ (the field itself): its mass,
    velocity, fluxes, thermo, turbulence, energy and species.

    The mass per unit volume of the mixture, M (alphaRho), is transported
    explicitly on the mass flux of the pressure equation,
    \f$ M = M^0 - \Delta t \, \nabla \cdot \dot{m}_L \f$, and receives the
    mass exchanged with the gas. Every face has two streams, the owner's and
    the neighbour's, each carrying the fraction and the mass of the side it
    leaves, upwind or by alphaScheme. The energy equation, for the sensible
    enthalpy or internal energy \f$ h_e \f$, is
    \f[
        \frac{\partial (M h_e)}{\partial t} + \nabla \cdot (\dot{m}_L h_e)
      + \frac{\partial (M K)}{\partial t} + \nabla \cdot (\dot{m}_L K)
      - \nabla \cdot (\alpha_M \alpha_{eff} \nabla h_e) + W_p
      = \sum_i \beta_i (T_i - T) + H + M \mathbf{U} \cdot \mathbf{g}
      + \alpha_M \dot{Q}
    \f]
    with K the kinetic energy per unit mass, \f$ \alpha_M = M/\rho \f$,
    \f$ \alpha_{eff} \f$ the effective thermal diffusivity, \f$ W_p \f$ the
    pressure work, \f$ \beta_i \f$ and \f$ T_i \f$ the heat exchange
    coefficient and temperature of node i, H the enthalpy of the mass
    received and \f$ \dot{Q} \f$ the heat release of the reactions. Every
    species but the inert one, the solvent, solves
    \f[
        \frac{\partial (M Y_j)}{\partial t} + \nabla \cdot (\dot{m}_L Y_j)
      - \nabla \cdot \left[ \alpha_M \left( \frac{\mu}{Sc}
      + \frac{\mu_t}{Sc_t} \right) \nabla Y_j \right]
      = S_j - K_j Y_j + \alpha_M \dot{\omega}_j
    \f]
    with \f$ S_j - K_j Y_j \f$ the mass received and \f$ \dot{\omega}_j \f$ the
    rate of the reactions (constant/chemistryProperties.\<phase\>). Both
    conserve energy and mass to round-off above residualAlpha. A model of
    the pseudo-turbulence adds the heat and mass fluxes of Peng et al.
    (2019). The thermo is a rhoThermo, a rhoReactionThermo with species; the
    turbulence model is built on the fraction floored at residualAlpha.

Usage
    The dictionary of the phase in constant/phaseProperties:
    \verbatim
    water
    {
        residualAlpha   1e-4;
        alphaScheme     upwind;     // optional

        // Where the thermo has species
        Sc              500;
        Sct             0.7;        // optional
        maxMassIter     50;         // optional
    }
    \endverbatim

    \table
        Property      | Description                      | Required | Default
        residualAlpha | Fraction below which the phase is absent | yes |
        alphaScheme   | Face interpolation of the fraction | no | upwind
        Sc            | Schmidt number of the solutes    | with species |
        Sct           | Turbulent Schmidt number         | no       | 0.7
        maxMassIter   | Most passes of the species mass fixed point | no | 50
    \endtable

Note
    The energy and species equations are one implicit Euler step with no
    relaxation, bounded only with upwind convection, an orthogonal mesh or
    uncorrected Laplacian, a scalar diffusivity and implicit sinks.
    An advective or waveTransmissive condition of the velocity is refused.

SourceFiles
    continuousPhase.C

\*---------------------------------------------------------------------------*/

#ifndef continuousPhase_H
#define continuousPhase_H

#include "volFields.H"
#include "surfaceFields.H"
#include "dimensionedScalar.H"
#include "rhoThermo.H"
#include "fvMatricesFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

template<class TransportModel>
class PhaseCompressibleTurbulenceModel;

/*---------------------------------------------------------------------------*\
                       Class continuousPhase Declaration
\*---------------------------------------------------------------------------*/

class basicSpecieMixture;
class basicChemistryModel;

class continuousPhase
:
    public volScalarField
{
    // Private data

        //- Name of the phase
        const word name_;

        //- The dictionary of the phase
        const dictionary dict_;

        //- Volume fraction below which the phase is taken as absent
        const dimensionedScalar residualAlpha_;

        //- Name of the scheme of OpenFOAM that interpolates the volume
        //  fraction and the mass on the faces (upwind by default)
        const word alphaScheme_;

        //- Thermophysical model
        autoPtr<rhoThermo> thermo_;

        //- Velocity
        volVectorField U_;

        //- Volumetric flux of the velocity
        autoPtr<surfaceScalarField> phiPtr_;

        //- Volumetric flux of the phase
        surfaceScalarField alphaPhi_;

        //- Mass flux of the phase
        surfaceScalarField alphaRhoPhi_;

        //- Owner's stream of the liquid on every face, the volumetric flux
        //  of the velocity of the owner's liquid
        autoPtr<surfaceScalarField> phiOwnPtr_;

        //- Neighbour's stream of the liquid on every face
        autoPtr<surfaceScalarField> phiNeiPtr_;

        //- Mass flux of the owner's stream, never negative
        surfaceScalarField alphaRhoPhiOwn_;

        //- Mass flux of the neighbour's stream, never positive
        surfaceScalarField alphaRhoPhiNei_;

        //- Mass of the phase per unit volume of the mixture [kg/m^3]
        volScalarField alphaRho_;

        //- Whether the mass has its first value, from the file of a
        //  restart or from the first volume fraction set
        bool alphaRhoSet_;

        //- Number of cells of this process whose fraction the last
        //  setAlpha clipped to zero
        label nClipped_;

        //- Largest overfill of those cells, in cell volumes
        scalar largestOverfill_;

        //- Kinetic energy per unit mass, |U|^2/2
        volScalarField K_;

        //- The species of the thermo, where the phase has species
        basicSpecieMixture* composition_;

        //- Index of the inert species, the solvent, -1 without species
        label inertIndex_;

        //- Schmidt number of the species in the phase
        scalar Sc_;

        //- Turbulent Schmidt number
        scalar Sct_;

        //- Largest number of passes of the fixed point of the species
        //  masses of a cell
        label maxMassIter_;

        //- The chemistry of the phase, where it reacts
        autoPtr<basicChemistryModel> chemistry_;

        //- Pseudo-turbulent diffusivity of the energy, a kinematic tensor
        //  [m^2/s], where a model of the pseudo-turbulence gives one
        autoPtr<volSymmTensorField> alphaPT_;

        //- Pseudo-turbulent diffusivity of the species [m^2/s]
        autoPtr<volSymmTensorField> DPT_;

        //- Patches the dispersed phase enters through where the pressure
        //  draws the mixture in; the liquid does not enter there
        boolList dispersedInflow_;

        //- Volume fraction the turbulence model is built on, the phase's
        //  floored at residualAlpha. At zero, the rows of the equations of
        //  the model in a cell without liquid have no diagonal.
        volScalarField alphaTurbulence_;

        //- Turbulence model
        autoPtr<PhaseCompressibleTurbulenceModel<continuousPhase>> turbulence_;


    // Private Member Functions

        //- Face value of a field with the scheme alphaScheme on a flux:
        //  the value of the cell the flux comes from, or its limited
        //  reconstruction
        tmp<surfaceScalarField> faceValue
        (
            const surfaceScalarField& flux,
            const volScalarField& f
        ) const;

        //- Set the mass of the phase on the boundary: the fraction times
        //  the density, the value of the cell across on a coupled patch
        void correctAlphaRhoBoundary();

        //- Set the mass fluxes of the two streams and their sum: each
        //  stream times the mass of the start of the step of the side it
        //  leaves, the boundary's mass where a stream enters the domain
        void correctMassFlux();


public:

    // Constructors

        //- Construct from the mesh, the dictionary of the phases and the
        //  name of the phase
        continuousPhase
        (
            const fvMesh& mesh,
            const dictionary& phaseProperties,
            const word& phaseName
        );

        //- No copy construct
        continuousPhase(const continuousPhase&) = delete;


    //- Destructor
    virtual ~continuousPhase();


    // Member Functions

        // Access

            //- Name of the phase
            const word& name() const
            {
                return name_;
            }

            //- Volume fraction below which the phase is taken as absent
            const dimensionedScalar& residualAlpha() const
            {
                return residualAlpha_;
            }

            //- Name of the face interpolation scheme of the volume fraction
            const word& alphaScheme() const
            {
                return alphaScheme_;
            }

            //- Thermophysical model
            const rhoThermo& thermo() const
            {
                return thermo_();
            }

            //- Non-const access to the thermophysical model
            rhoThermo& thermo()
            {
                return thermo_();
            }

            //- Density
            const volScalarField& rho() const
            {
                return thermo_->rho();
            }

            //- Velocity
            const volVectorField& U() const
            {
                return U_;
            }

            //- Non-const access to the velocity
            volVectorField& U()
            {
                return U_;
            }

            //- Volumetric flux of the velocity
            const surfaceScalarField& phi() const
            {
                return phiPtr_();
            }

            //- Non-const access to the volumetric flux of the velocity
            surfaceScalarField& phi()
            {
                return phiPtr_();
            }

            //- Volumetric flux of the phase
            const surfaceScalarField& alphaPhi() const
            {
                return alphaPhi_;
            }

            //- Non-const access to the volumetric flux of the phase
            surfaceScalarField& alphaPhi()
            {
                return alphaPhi_;
            }

            //- Mass flux of the phase
            const surfaceScalarField& alphaRhoPhi() const
            {
                return alphaRhoPhi_;
            }

            //- Non-const access to the mass flux of the phase
            surfaceScalarField& alphaRhoPhi()
            {
                return alphaRhoPhi_;
            }

            //- Owner's stream of the liquid on every face
            const surfaceScalarField& phiOwn() const
            {
                return phiOwnPtr_();
            }

            //- Neighbour's stream of the liquid on every face
            const surfaceScalarField& phiNei() const
            {
                return phiNeiPtr_();
            }

            //- Mass flux of the owner's stream, never negative
            const surfaceScalarField& alphaRhoPhiOwn() const
            {
                return alphaRhoPhiOwn_;
            }

            //- Mass flux of the neighbour's stream, never positive
            const surfaceScalarField& alphaRhoPhiNei() const
            {
                return alphaRhoPhiNei_;
            }

            //- Implicit convection of a field of the phase on the mass
            //  fluxes of its two streams, each with the scheme of the case
            //  for div(alphaRhoPhi,f), so taken from the side it leaves
            template<class Type>
            tmp<fvMatrix<Type>> convection
            (
                const GeometricField<Type, fvPatchField, volMesh>& f
            ) const;

            //- Explicit convection of a field on the two streams
            template<class Type>
            tmp<GeometricField<Type, fvPatchField, volMesh>> convectionDiv
            (
                const GeometricField<Type, fvPatchField, volMesh>& f
            ) const;

            //- Face flux of a field convected on the two streams
            template<class Type>
            tmp<GeometricField<Type, fvsPatchField, surfaceMesh>>
            convectionFlux
            (
                const GeometricField<Type, fvPatchField, volMesh>& f
            ) const;

            //- Number of cells of this process whose fraction the last
            //  setAlpha clipped to zero, the dispersed phase overfilling them
            label nClipped() const
            {
                return nClipped_;
            }

            //- Largest overfill of those cells, in cell volumes
            scalar largestOverfill() const
            {
                return largestOverfill_;
            }

            //- Mass of the phase per unit volume of the mixture
            const volScalarField& alphaRho() const
            {
                return alphaRho_;
            }

            //- Non-const access to the mass of the phase
            volScalarField& alphaRho()
            {
                return alphaRho_;
            }

            //- Volume fraction of the mass of the phase at its density,
            //  alphaRho/rho: the fraction the interphase forces and the
            //  momentum inertia take, which carries no share of the deficit
            tmp<volScalarField> alphaFromMass() const;

            //- Kinetic energy per unit mass of the last energy equation
            const volScalarField& K() const
            {
                return K_;
            }

            //- Turbulent thermal diffusivity of the turbulence model, zero
            //  for a laminar one
            tmp<volScalarField> alphat() const;

            //- Turbulence model
            const PhaseCompressibleTurbulenceModel<continuousPhase>&
                turbulence() const;

            //- Non-const access to the turbulence model
            PhaseCompressibleTurbulenceModel<continuousPhase>& turbulence();

            //- Stress term of the momentum equation of the liquid, on the
            //  harmonic face values of alpha rho nuEff; a Reynolds-stress
            //  model is taken with couplingFactor 0
            tmp<fvVectorMatrix> divDevRhoReff(volVectorField& U) const;

            //- Divergence of the effective stress of the liquid per unit
            //  volume of liquid, div(alpha_L tau_L)/alpha_L, explicit; the
            //  opposite of fvc::div(devRhoReff)
            tmp<volVectorField> divTau() const;


        // Transport properties, for the turbulence model

            //- Kinematic viscosity
            tmp<volScalarField> nu() const
            {
                return thermo_->nu();
            }

            //- Kinematic viscosity on a patch
            tmp<scalarField> nu(const label patchi) const
            {
                return thermo_->nu(patchi);
            }

            //- Dynamic viscosity
            tmp<volScalarField> mu() const
            {
                return thermo_->mu();
            }

            //- Dynamic viscosity on a patch
            tmp<scalarField> mu(const label patchi) const
            {
                return thermo_->mu(patchi);
            }

            //- Thermal conductivity
            tmp<volScalarField> kappa() const
            {
                return thermo_->kappa();
            }

            //- Thermal conductivity on a patch
            tmp<scalarField> kappa(const label patchi) const
            {
                return thermo_->kappa(patchi);
            }

            //- Effective thermal conductivity
            tmp<volScalarField> kappaEff(const volScalarField& alphat) const
            {
                return thermo_->kappaEff(alphat);
            }

            //- Effective thermal conductivity on a patch
            tmp<scalarField> kappaEff
            (
                const scalarField& alphat,
                const label patchi
            ) const
            {
                return thermo_->kappaEff(alphat, patchi);
            }

            //- Thermal diffusivity for enthalpy
            tmp<volScalarField> alpha() const
            {
                return thermo_->alpha();
            }

            //- Thermal diffusivity for enthalpy on a patch
            tmp<scalarField> alpha(const label patchi) const
            {
                return thermo_->alpha(patchi);
            }

            //- Effective thermal diffusivity for enthalpy
            tmp<volScalarField> alphaEff(const volScalarField& alphat) const
            {
                return thermo_->alphaEff(alphat);
            }

            //- Effective thermal diffusivity for enthalpy on a patch
            tmp<scalarField> alphaEff
            (
                const scalarField& alphat,
                const label patchi
            ) const
            {
                return thermo_->alphaEff(alphat, patchi);
            }

            //- Thermal diffusivity for the energy of the phase
            tmp<volScalarField> alphahe() const
            {
                return thermo_->alphahe();
            }

            //- Thermal diffusivity for the energy of the phase on a patch
            tmp<scalarField> alphahe(const label patchi) const
            {
                return thermo_->alphahe(patchi);
            }


        // Edit

            //- Set the volume fraction to one minus the fraction of the
            //  dispersed phase, within [0, 1]; the first time, without a mass
            //  read, the mass is the fraction times the density
            void setAlpha(const volScalarField& dispersedAlpha);

            //- Transport the mass explicitly from the start of the step on
            //  the mass flux: alphaRho = alphaRho^0 - dt div(alphaRhoPhi)
            void transportMass();

            //- Set the fraction of the turbulence model from the phase's
            void correctAlphaTurbulence();

            //- Whether the velocity of the phase fixes its flux through a
            //  patch: a condition that is not assignable, but for inletOutlet
            //  and those of a velocity the pressure draws in
            bool fixesFlux(const label patchi) const;

            //- Set the patches the dispersed phase enters through where the
            //  pressure draws the mixture in
            void setDispersedInflow(const boolList& inflow)
            {
                dispersedInflow_ = inflow;
            }

            //- Set the volume fraction on the boundary to what the
            //  dispersed phase leaves, zero where the dispersed phase enters
            //  (setDispersedInflow), the cell across on a coupled patch
            void correctBoundary
            (
                volScalarField& alpha,
                const volScalarField& dispersedAlpha
            ) const;

            //- Volume fraction on the faces, by alphaScheme from the side
            //  the flux of the velocity comes from, the linear interpolate
            //  where that flux is zero
            tmp<surfaceScalarField> alphaf() const;

            //- The same of the volume fraction of the start of the step,
            //  which the pressure equation counts the flux of the phase
            //  with, held through its correctors
            tmp<surfaceScalarField> alphafStart() const;

            //- Face value of a given fraction, by the rules of alphaf
            tmp<surfaceScalarField> alphaf(const volScalarField& alpha) const;

            //- Harmonic mean of a field on the two sides of every face,
            //  unweighted, zero where a side is zero; the boundary value on a
            //  patch that is not coupled
            tmp<surfaceScalarField> harmonicFaceValue
            (
                const volScalarField& f
            ) const;

            //- Set the volume and mass fluxes of the phase from its two
            //  streams, each with the fraction and the mass of the start of
            //  the step of the side it leaves
            void correctFluxes();

            //- Set the two streams of the liquid on every face, the flux of
            //  the velocity to their net, and the volume and mass fluxes
            //  from them
            void setStreams
            (
                const surfaceScalarField& phiOwn,
                const surfaceScalarField& phiNei
            );

            //- Face fraction of the start of the step each stream carries,
            //  by alphaScheme from the side it leaves (the patch value for
            //  the neighbour's stream on the boundary)
            void streamFractions
            (
                const surfaceScalarField& phiOwn,
                const surfaceScalarField& phiNei,
                surfaceScalarField& alphaOwn,
                surfaceScalarField& alphaNei
            ) const;

            //- Volume flux the two streams carry, each with the fraction of
            //  the start of the step of its side
            tmp<surfaceScalarField> streamVolumeFlux
            (
                const surfaceScalarField& phiOwn,
                const surfaceScalarField& phiNei
            ) const;

            //- Correct the thermophysical model
            void correctThermo();

            //- Whether the phase has species
            bool species() const
            {
                return composition_ != nullptr;
            }

            //- The species of the thermo of the phase
            const basicSpecieMixture& composition() const;

            //- Index of the inert species, the solvent
            label inertIndex() const
            {
                return inertIndex_;
            }

            //- Schmidt number of the species in the phase
            scalar Sc() const
            {
                return Sc_;
            }

            //- Whether the phase reacts
            bool reacting() const
            {
                return chemistry_.valid();
            }

            //- The chemistry of the phase, where it reacts
            const basicChemistryModel& chemistry() const;

            //- Solve for the mass fractions of the species but the inert
            //  one with the mass each receives per unit volume and time,
            //  S_j - K_j Y_j [kg/m^3/s]; the inert species takes the rest
            void solveSpecies
            (
                const PtrList<volScalarField>& S,
                const PtrList<volScalarField>& K
            );

            //- The same with nothing received
            void solveSpecies();

            //- Add to the phase in every cell the mass of every species
            //  given [kg/m^3/s], none negative, over the step without
            //  transport; the mass fractions follow
            void addSpeciesMass(const PtrList<volScalarField>& dm);

            //- Set the pseudo-turbulent diffusivities of the energy and of
            //  the species, kinematic tensors added to the molecular and
            //  turbulent ones
            void setPseudoTurbulentDiffusivities
            (
                const volSymmTensorField& alphaPT,
                const volSymmTensorField& DPT
            );

            //- Solve the energy equation with the heat the phase receives
            //  per unit volume of the mixture [W/m^3], then correct the
            //  thermophysical model
            void solveEnergy(const volScalarField& Q);

            //- The same with the heat KT - K T of the exchange with the
            //  nodes, implicit in the temperature: K = sum_i K_i and
            //  KT = sum_i K_i T_i
            void solveEnergy
            (
                const volScalarField& K,
                const volScalarField& KT
            );

            //- The same with the enthalpy H [W/m^3] of the mass the phase
            //  received over the step, which is already in alphaRho
            void solveEnergy
            (
                const volScalarField& K,
                const volScalarField& KT,
                const volScalarField& H
            );

            //- Correct the turbulence model
            void correctTurbulence();


    // Member Operators

        //- No copy assignment
        void operator=(const continuousPhase&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "continuousPhaseTemplates.C"
#endif

#endif

// ************************************************************************* //
