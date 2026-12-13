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
    Foam::dispersedPhase

Description
    The dispersed phase of kineticBubbleFoam, the bubbles: a population
    balance of their size and velocity, closed with one velocity per size
    node, whose fields are computed from the nodes.

    The quadrature, read from constant/quadratureProperties.\<phase\>, is
    monokinetic: the moments \f$ \langle x^k \rangle \f$, \f$ k < 2N \f$, and
    \f$ \langle x^k \mathbf{u} \rangle \f$, \f$ k < N \f$, are inverted to N
    nodes of weight \f$ w_i \f$, a number density, size \f$ x_i \f$ and
    velocity \f$ \mathbf{U}^T_i \f$. The fields of the phase are
    \f[
        \alpha_i = w_i V(x_i), \qquad
        \alpha = \sum_i \alpha_i, \qquad
        d = \frac{1}{\alpha} \sum_i \alpha_i d_i, \qquad
        \mathbf{U} = \frac{1}{\alpha} \sum_i \alpha_i \mathbf{U}^T_i
    \f]
    with V the volume of a bubble of the size: \f$ x/\rho \f$ for a mass,
    x for a volume, \f$ \pi x^3/6 \f$ for a length; a compressible gas needs
    a mass. The diameter \f$ d_i \f$ the forces take is bounded to
    [minD, maxD]. Every node also has the velocity \f$ \mathbf{U}_i \f$ of
    its momentum equation (U.\<phase\>.\<i\>). A node that carries less than
    the share \f$ s_r \f$ (resolvedShare) of the bubbles of its cell is
    blended towards the velocity of the liquid plus its terminal slip, with
    the weight \f$ \min(\alpha_i/(s_r \alpha), 1) \f$ on its own velocity.

    With the size a mass, the quadrature may carry, conditioned on it, the
    sensible enthalpy (nScalars 1, energy sensibleEnthalpy), which gives
    every node its temperature, required in [TMin, TMax], and its density,
    and the mass fractions of the species (nScalars one plus their number,
    a rhoReactionThermo). The nodes then exchange mass and heat with the
    liquid (dissolution, evaporation, boiling, nucleation, reaction, heat
    transfer and the work of the pressure), each exchange relaxing a node
    exponentially over the step and implicit in the liquid, conserving mass
    and energy. A node below the mass of a bubble of diameter minD is
    removed, its content given to the liquid. laplacePressure puts the gas
    of a node at \f$ p + 4 \sigma/d_i \f$; nodeTransport gives every node
    its own viscosity and conductivity. The thermo is a rhoThermo read from
    constant/thermophysicalProperties.\<phase\>.

Usage
    The dictionary of the phase in constant/phaseProperties:
    \verbatim
    air
    {
        residualAlpha   1e-3;
        minD            1e-4;
        maxD            5e-2;
        Sc              { NH3 0.8; }    // optional
        nodeTransport   no;             // optional
        resolvedShare   1e-2;           // optional
        laplacePressure no;             // optional
        laplaceMaxIter  20;             // optional
        laplaceTolerance 1e-12;         // optional
        TMin            100;            // optional
        TMax            5000;           // optional
    }
    \endverbatim

    \table
        Property        | Description                    | Required | Default
        residualAlpha   | Fraction below which the phase is absent | yes |
        minD            | Smallest diameter of a node [m]   | yes      |
        maxD            | Largest diameter of a node [m]    | yes      |
        Sc              | Schmidt numbers nu/D of the species in the gas | no |
        nodeTransport   | Own viscosity and conductivity of every node | no | no
        resolvedShare   | Share of the cell below which U(i) blends | no | 1e-2
        laplacePressure | Gas of every node at p + 4 sigma/d | no      | no
        laplaceMaxIter  | Most iterations of the density inside | no | 20
        laplaceTolerance | Relative change of that density | no   | 1e-12
        TMin            | Lowest temperature of the gas [K] | no      | 100
        TMax            | Highest temperature of the gas [K] | no     | 5000
    \endtable

    Sc gives the Schmidt number of every species whose diffusivity in the
    gas a model needs: the gas side of the mass transfer (twoResistance)
    and the vapour of the evaporation. nodeTransport and laplacePressure
    need a quadrature that carries the enthalpy; laplacePressure also needs
    the surface tension of the pair in the sigma list. TMin and TMax act
    where the bubbles carry their enthalpy.

See also
    Foam::continuousPhase

Note
    A node present in a cell (above residualAlpha) with bubbles larger than
    maxD has its forces at maxD and its kernels at its own diameter, while
    its mass stays that of its size. The run warns the first time and
    reports the cells and the largest diameter every step after: maxD is to
    be set above the largest bubbles the models produce, not at the size of
    the bubbles injected.

SourceFiles
    dispersedPhase.C

\*---------------------------------------------------------------------------*/

#ifndef dispersedPhase_H
#define dispersedPhase_H

#include "volFields.H"
#include <functional>
#include "surfaceFields.H"
#include "dimensionedScalar.H"
#include "rhoThermo.H"
#include "populationBalanceModel.H"
#include "velocityPDFTransportModel.H"
#include "quadratureApproximations.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class basicSpecieMixture;
class basicChemistryModel;

/*---------------------------------------------------------------------------*\
                        Class dispersedPhase Declaration
\*---------------------------------------------------------------------------*/

class dispersedPhase
:
    public volScalarField
{
public:

    //- The quantity the size coordinate measures
    enum class sizeMeasure
    {
        mass,
        volume,
        length
    };


private:

    // Private data

        //- Name of the phase
        const word name_;

        //- The dictionary of the phase
        const dictionary dict_;

        //- Volume fraction below which the phase is taken as absent
        const dimensionedScalar residualAlpha_;

        //- Smallest diameter of a node [m]
        const dimensionedScalar minD_;

        //- Largest diameter of a node [m]
        const dimensionedScalar maxD_;

        //- Schmidt numbers of the species in the gas, by species name
        const dictionary Sc_;

        //- Whether every node has the viscosity and the conductivity of its
        //  own state, else those of the phase
        const bool nodeTransport_;

        //- Dynamic viscosity of every node, with nodeTransport
        PtrList<volScalarField> mus_;

        //- Thermal conductivity of every node, with nodeTransport
        PtrList<volScalarField> kappas_;

        //- Share of the bubbles of its cell below which the velocity of a
        //  node is blended towards that of its bubbles in the liquid
        const scalar resolvedShare_;

        //- Whether the gas of every node is at the pressure inside its
        //  bubbles, p + 4 sigma/d, rather than at the pressure of the cell
        const bool laplacePressure_;

        //- The surface tension of the bubbles and the other phase, read
        //  with laplacePressure, zero without [N/m]
        scalar sigma_;

        //- Largest number of iterations of the fixed point of the density
        //  of a node at the pressure inside its bubbles
        const label laplaceMaxIter_;

        //- Relative change of that density at which the fixed point stops
        const scalar laplaceTolerance_;

        //- Fixed points of that density that reached laplaceMaxIter
        //  unconverged since the last warning
        mutable label nRhoUnconverged_;

        //- Largest relative change of the density they were left with
        mutable scalar rhoChangeMax_;

        //- Lowest temperature of the thermo of the gas [K]; a node of an
        //  enthalpy below that of its gas there stops the run
        const scalar TMin_;

        //- Highest temperature of the thermo of the gas [K]; a node of an
        //  enthalpy above that of its gas there stops the run
        const scalar TMax_;

        //- Thermophysical model, built before the population balance
        autoPtr<rhoThermo> thermo_;

        //- Mean velocity, weighted by the volume fraction of the nodes
        volVectorField U_;

        //- Volumetric flux of the mean velocity
        surfaceScalarField phi_;

        //- Volumetric flux of the phase
        surfaceScalarField alphaPhi_;

        //- Mass flux of the phase
        surfaceScalarField alphaRhoPhi_;

        //- Population balance properties
        IOdictionary pbeDict_;

        //- Population balance
        autoPtr<populationBalanceModel> populationBalance_;

        //- The population balance as the transport of its moments, whose
        //  advection scheme carries the fluxes of the nodes
        PDFTransportModels::velocityPDFTransportModel& transport_;

        //- The quadrature of the population balance
        velocityQuadratureApproximation& quadrature_;

        //- Index of the size among the abscissae of a node
        const label sizeIndex_;

        //- What the size coordinate measures
        const sizeMeasure sizeMeasure_;

        //- Index of the enthalpy among the abscissae of a node, -1 where
        //  the bubbles carry none
        const label enthalpyIndex_;

        //- Velocity of every node, the one its momentum equation sets
        PtrList<volVectorField> Us_;

        //- For every cell the first prepareFluxes of the step ranked anew,
        //  the node each node takes its velocity from; empty for the other
        //  cells, and with no cells where none was ranked anew
        labelListList startRanking_;

        //- For every node, on every boundary face, the node it takes its
        //  velocity from in the cell across a coupled patch, and in the
        //  cell of the face elsewhere; set where startRankingAny_
        List<labelList> startRankingAcross_;

        //- Whether a cell of any processor was ranked anew
        bool startRankingAny_;

        //- Size abscissa of every node at the last prepareFluxes, the nodes
        //  of the start of the step whose face weights the scheme keeps
        PtrList<volScalarField> startSizes_;

        //- Whether an exchange changed the nodes since the moments were
        //  last rebuilt from them
        bool nodesAhead_;

        //- Volume fraction of every node
        PtrList<volScalarField> alphas_;

        //- Diameter of every node
        PtrList<volScalarField> ds_;

        //- Temperature of every node, where the bubbles carry their
        //  enthalpy
        PtrList<volScalarField> Ts_;

        //- Density of every node, where the bubbles carry their enthalpy
        PtrList<volScalarField> rhos_;

        //- Index of the first species among the abscissae of a node, -1
        //  where the bubbles carry no composition
        label speciesIndex_;

        //- The species of the thermo, where the bubbles carry their
        //  composition
        const basicSpecieMixture* composition_;

        //- The chemistry of the gas, where the bubbles react
        autoPtr<basicChemistryModel> chemistry_;

        //- Shares of the mass transfer of the step, of every node and
        //  every species that dissolves, from massTransferShares
        List<List<scalarField>> massShares_;

        //- Solubilities of the species that dissolve, from
        //  massTransferShares
        List<scalarField> massSolubilities_;

        //- Index in the gas of every species that dissolves
        labelList massSpecies_;

        //- Mean diameter, weighted by the volume fraction of the nodes
        volScalarField d_;

        //- Whether the diameters above maxD were warned about
        bool maxDWarned_;

        //- Time index of the last report of the diameters above maxD
        label maxDReportIndex_;


    // Private Member Functions

        //- The thermo of the phase: a rhoReactionThermo where the
        //  dictionary of the quadrature gives the bubbles a composition, a
        //  rhoThermo otherwise
        static autoPtr<rhoThermo> newThermo
        (
            const fvMesh& mesh,
            const word& phaseName
        );

        //- Reduce and report the number of cells and the largest diameter
        //  of every node present (above residualAlpha) with bubbles larger
        //  than maxD: a warning the first time, then one line per step
        void reportMaxD(labelList& nAboveMaxD, scalarList& dAboveMaxD);

        //- The mass fractions of a node from its abscissae at a cell, or
        //  at a face of a patch where patchi is not -1, clipped to [0, 1]
        //  and normalised
        void nodeComposition
        (
            const label nodei,
            const label i,
            const label patchi,
            scalarField& Y
        ) const;

        //- Sensible enthalpy of a composition at a pressure and temperature
        scalar mixtureHs
        (
            const scalarField& Y,
            const scalar p,
            const scalar T
        ) const;

        //- Heat capacity at constant pressure of a composition
        scalar mixtureCp
        (
            const scalarField& Y,
            const scalar p,
            const scalar T
        ) const;

        //- Density of a composition, 1/rho = sum_j Y_j/rho_j
        scalar mixtureRho
        (
            const scalarField& Y,
            const scalar p,
            const scalar T
        ) const;

        //- Temperature at which a composition has the sensible enthalpy h,
        //  by Newton's method from T0
        scalar mixtureT
        (
            const scalarField& Y,
            const scalar h,
            const scalar p,
            const scalar T0
        ) const;

        //- Laplace pressure 4 sigma/d of a bubble of the given size and
        //  density, d bounded below by minD; zero without laplacePressure
        //  and for a size of zero
        scalar laplacePressureOf(const scalar size, const scalar rho) const;

        //- Density of a node of the given size in a cell at the pressure p,
        //  rhoAt being that of its gas at a pressure: rhoAt(p), or with
        //  laplacePressure the fixed point rhoAt(p + 4 sigma/d(rho)) from rho0
        scalar nodeRho
        (
            const scalar size,
            const scalar p,
            const scalar rho0,
            const std::function<scalar(scalar)>& rhoAt
        ) const;

        //- The same on the equation of state of the thermo, over the cells
        //  given, for weights w, sizes, pressures p and temperatures T: rho
        //  holds the densities the iteration starts from and takes the result
        void nodeRhoEoS
        (
            const scalarField& w,
            const scalarField& size,
            const scalarField& p,
            const scalarField& T,
            const labelList& cells,
            scalarField& rho
        ) const;

        //- Warn of the fixed points of nodeRho and nodeRhoEoS that reached
        //  laplaceMaxIter unconverged since the last call, with their number
        //  and largest change, and reset the count
        void warnNodeRho() const;

        //- Stop with an error if the nodes hold changes of an exchange that
        //  the moments do not, which the operation named would discard
        void checkMomentsCurrent(const char* what) const;

        //- Stop with the state of the cell: node nodei has in cell celli an
        //  enthalpy outside [hMin, hMax], those of its gas at TMin and TMax;
        //  Y is its composition, empty where the bubbles carry none
        void nodeRangeError
        (
            const label nodei,
            const label celli,
            const scalar hMin,
            const scalar hMax,
            const scalarField& Y
        ) const;

        //- What the size coordinate of the quadrature measures, stopping
        //  if its weights are not number densities
        sizeMeasure calcSizeMeasure() const;

        //- Set the moments back to the start of the step and invert them;
        //  return, for every cell ranked anew, the node of weight before it
        //  each new node is nearest to in size (empty where no cell is)
        labelListList nodesAtStart();

        //- Permute the velocities of the nodes in the cells of the map
        void matchVelocities
        (
            const labelListList& from,
            PtrList<volVectorField>& Us
        ) const;

        //- The velocities given, which belong to the nodes as they are, on
        //  the nodes of the start of the step (nodesAtStart), kept with match
        //  as those of the nodes, which the velocity abscissae then take
        PtrList<volVectorField> startVelocities
        (
            const PtrList<volVectorField>& Us,
            const bool match
        );

        //- Index of the enthalpy among the abscissae of a node, or -1 if
        //  the quadrature carries no scalar besides the size; stops if it
        //  carries one that is not an enthalpy per unit mass
        label calcEnthalpyIndex() const;

        //- Volume of a bubble of the given size and density
        tmp<volScalarField> bubbleVolume
        (
            const volScalarField& size,
            const volScalarField& rho
        ) const;

        //- Diameter of a bubble of the given size and density
        tmp<volScalarField> bubbleDiameter
        (
            const volScalarField& size,
            const volScalarField& rho
        ) const;

        //- Temperature and density of every node from its enthalpy and the
        //  pressure; stops where the enthalpy of a node in a cell is
        //  outside those of its gas at TMin and TMax
        void correctNodeThermo();

        //- Enthalpy and composition of the phase, the means of the nodes
        //  over their mass, its thermo from them, and its density, the mass
        //  of the nodes over their volume
        void correctPhaseThermo();

        //- The population balance as the transport of the moments of a
        //  velocity distribution; stops if it is not one
        static PDFTransportModels::velocityPDFTransportModel& transportOf
        (
            populationBalanceModel& populationBalance
        );

        //- Volume of one bubble of a node, from its size
        tmp<volScalarField> nodeBubbleVolume(const label nodei) const;

        //- Volume of one bubble of a node as the fluxes of the scheme carry
        //  it: of its size at the last prepareFluxes, at its density now
        tmp<volScalarField> fluxBubbleVolume(const label nodei) const;

        //- Volume fraction of a node from its weight and size
        tmp<volScalarField> nodeAlpha(const label nodei) const;

        //- Set the volume and mass fluxes of the phase from the fluxes of
        //  the nodes the scheme holds
        void updateFluxesFromNodes();


public:

    // Constructors

        //- Construct from the mesh, the dictionary of the phases and the
        //  name of the phase
        dispersedPhase
        (
            const fvMesh& mesh,
            const dictionary& phaseProperties,
            const word& phaseName
        );

        //- No copy construct
        dispersedPhase(const dispersedPhase&) = delete;


    //- Destructor
    virtual ~dispersedPhase();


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

            //- Thermophysical model
            const rhoThermo& thermo() const
            {
                return thermo_();
            }

            //- Non-const access to the thermophysical model, whose density
            //  a solver corrects with the pressure
            rhoThermo& thermo()
            {
                return thermo_();
            }

            //- Density of the phase: the mass of the nodes over their
            //  volume where the bubbles carry their enthalpy
            const volScalarField& rho() const
            {
                return thermo_->rho();
            }

            //- Whether the bubbles carry their enthalpy
            bool energy() const
            {
                return enthalpyIndex_ != -1;
            }

            //- Index of the size among the abscissae of a node
            label sizeIndex() const
            {
                return sizeIndex_;
            }

            //- Index of the enthalpy among the abscissae of a node, -1
            //  where the bubbles carry none
            label enthalpyIndex() const
            {
                return enthalpyIndex_;
            }

            //- Density of a node: its own where the bubbles carry their
            //  enthalpy, that of the phase otherwise
            const volScalarField& rho(const label nodei) const
            {
                if (energy())
                {
                    return rhos_[nodei];
                }

                return rho();
            }

            //- Temperature of a node: its own where the bubbles carry their
            //  enthalpy, that of the phase otherwise
            const volScalarField& T(const label nodei) const
            {
                if (energy())
                {
                    return Ts_[nodei];
                }

                return thermo_->T();
            }

            //- Sensible enthalpy of a node per unit mass, its abscissa,
            //  where the bubbles carry their enthalpy
            const volScalarField& h(const label nodei) const;

            //- Whether the bubbles carry their composition
            bool species() const
            {
                return composition_ != nullptr;
            }

            //- The species of the thermo of the phase, where the bubbles
            //  carry their composition
            const basicSpecieMixture& composition() const;

            //- Mass fraction of a species of a node, its abscissa, where the
            //  bubbles carry their composition
            const volScalarField& Y
            (
                const label nodei,
                const label speciei
            ) const;

            //- Heat capacity of a node at constant pressure, at its
            //  temperature, or that of the phase where the bubbles carry no
            //  enthalpy
            tmp<volScalarField> Cp(const label nodei) const;

            //- Weight of the velocity of the moments in that of a node, its
            //  share of the bubbles of its cell over resolvedShare up to one,
            //  zero where there are no bubbles
            tmp<volScalarField> resolvedWeight(const label nodei) const;

            //- Whether every node has the viscosity and the conductivity of
            //  its own state
            bool nodeTransport() const
            {
                return nodeTransport_;
            }

            //- Whether the gas of every node is at the pressure inside its
            //  bubbles, p + 4 sigma/d, rather than at the pressure of the
            //  cell
            bool laplacePressure() const
            {
                return laplacePressure_;
            }

            //- Surface tension of the bubbles and the other phase, read with
            //  laplacePressure, zero without [N/m]
            scalar sigma() const
            {
                return sigma_;
            }

            //- Pressure inside a bubble of diameter d in a cell at the
            //  pressure p: p + 4 sigma/d with laplacePressure, d bounded
            //  below by minD, p without
            scalar pressureInside(const scalar p, const scalar d) const;

            //- Dynamic viscosity of a node: its own with nodeTransport, else
            //  that of the phase
            tmp<volScalarField> mu(const label nodei) const;

            //- Kinematic viscosity of a node: its viscosity over its density
            //  with nodeTransport, else that of the phase
            tmp<volScalarField> nu(const label nodei) const;

            //- Thermal conductivity of a node: its own with nodeTransport,
            //  else that of the phase
            tmp<volScalarField> kappa(const label nodei) const;

            //- The quadrature of the population balance
            const velocityQuadratureApproximation& quadrature() const
            {
                return quadrature_;
            }

            //- Number of nodes
            label nNodes() const
            {
                return quadrature_.nodes().size();
            }

            //- Volume fraction of a node
            const volScalarField& alpha(const label nodei) const
            {
                return alphas_[nodei];
            }

            //- Diameter of a node
            const volScalarField& d(const label nodei) const
            {
                return ds_[nodei];
            }

            //- Mean diameter, weighted by the volume fraction of the nodes
            const volScalarField& d() const
            {
                return d_;
            }

            //- The velocities of the nodes, the ones their momentum
            //  equations set
            const PtrList<volVectorField>& Us() const
            {
                return Us_;
            }

            //- Velocity of a node, the one its momentum equation sets
            const volVectorField& U(const label nodei) const
            {
                return Us_[nodei];
            }

            //- Non-const access to the velocity of a node, which its
            //  momentum equation sets
            volVectorField& U(const label nodei)
            {
                return Us_[nodei];
            }

            //- Velocity of a node after transport, the velocity abscissa
            //  of the quadrature
            const volVectorField& UT(const label nodei) const
            {
                return quadrature_.nodes()[nodei].velocityAbscissae();
            }

            //- Mean velocity, weighted by the volume fraction of the nodes
            const volVectorField& U() const
            {
                return U_;
            }

            //- Volumetric flux of the mean velocity
            const surfaceScalarField& phi() const
            {
                return phi_;
            }

            //- Volumetric flux of the phase
            const surfaceScalarField& alphaPhi() const
            {
                return alphaPhi_;
            }

            //- Mass flux of the phase
            const surfaceScalarField& alphaRhoPhi() const
            {
                return alphaRhoPhi_;
            }

            //- Largest Courant number of the velocities of the momentum
            //  equations of the nodes on the present step, their boundary
            //  conditions evaluated
            scalar velocityCoNum() const;

            //- The factor on the present step up to which the transport of
            //  the moments is realizable, on the faces of its last update
            scalar realizableDeltaTFactor() const;


        // Edit

            //- Transport the moments over the step with the velocities of
            //  the nodes, rebuild them from those velocities, integrate their
            //  sources and compute the fields of the phase
            void solve();

            //- Share of the owner side of every face in the face value of a
            //  quantity of a node, on the nodes prepareFluxes left: its weight
            //  on that side over that on the two, one half where it is on none
            tmp<surfaceScalarField> presenceShare(const label nodei) const;

            //- Volume fraction of a node on the faces, on the nodes
            //  prepareFluxes left: of the side the sign of direction gives,
            //  the mean of the two where it is zero, zero where patches set it
            tmp<surfaceScalarField> faceFraction
            (
                const label nodei,
                const surfaceScalarField& direction
            ) const;

            //- Set one volume flux per node on every face, after
            //  prepareFluxes: the moments are carried upwind on it
            void setNodeFaceFluxes(const PtrList<surfaceScalarField>& phis);

            //- Set the volume flux of every node on each side of every face,
            //  after prepareFluxes: the moments of a side leave on the flux of
            //  that side where it points out of it (the kinetic form)
            void setNodeFaceFluxes
            (
                const PtrList<surfaceScalarField>& phiOwns,
                const PtrList<surfaceScalarField>& phiNeis
            );

            //- Flux of a velocity on each side of every face as the kinetic
            //  flux of a node is built: from the cell of the side, the cell
            //  across on a coupled patch, turned onto the face on a wedge
            void sideFluxes
            (
                const label nodei,
                const volVectorField& U,
                surfaceScalarField& phiOwn,
                surfaceScalarField& phiNei
            ) const;

            //- Volume fraction of a node on each side of every face with
            //  which a pressure equation counts the response of its flux:
            //  on the side the flux leaves, or on one at zero flux
            void countedFractions
            (
                const label nodei,
                surfaceScalarField& own,
                surfaceScalarField& nei
            ) const;

            //- Invert the moments of the start of the step and make the
            //  scheme ready to take one flux per node; return the velocities
            //  given on those nodes, kept with match (startVelocities)
            PtrList<volVectorField> prepareFluxes
            (
                const PtrList<volVectorField>& Us,
                const bool match = false
            );

            //- Permute a face field kept per node from one step to the next
            //  as the velocities of the cell of the owner's side (ownerSide)
            //  or of the neighbour's, across a coupled patch included
            void matchFaceHistories
            (
                PtrList<surfaceScalarField>& phis,
                const bool ownerSide
            ) const;

            //- Permute a cell field kept per node from one step to the next
            //  in the cells ranked anew, as their velocities
            void matchNodeFields(PtrList<volScalarField>& fields) const;

            //- Volume flux of a node through the faces, on the fluxes set
            tmp<surfaceScalarField> nodeFlux(const label nodei) const;

            //- Bound the fluxes of the nodes so that no cell loses more of a
            //  node than it holds at the start of the step; no phase carries
            //  the volume flux cut (relinquishedFlux)
            void limitFluxes();

            //- Volume flux the limiter cut from the nodes
            const surfaceScalarField& relinquishedFlux() const;

            //- Number of cells whose fluxes were limited last
            label fluxesLimited() const;

            //- Number of cells whose nodes' enthalpy or composition was
            //  bounded last on the faces they leave through
            label scalarsBounded() const;

            //- Flux of a node on the owner side of the faces as the transport
            //  takes it: the one set, clipped on a patch the nodes leave
            //  through so that none enters unless the patch lets them in
            const surfaceScalarField& phiOwn(const label nodei) const;

            //- The same on the neighbour side of the faces
            const surfaceScalarField& phiNei(const label nodei) const;

            //- Whether the pressure of a solver corrects the flux of the
            //  nodes through a patch
            bool correctable(const label patchi) const;

            //- Whether the nodes enter through a patch the pressure corrects
            //  their flux through, where the correction points inside: the
            //  outflow patch with inflow yes, the top of a headspace
            bool admitsInflow(const label patchi) const;

            //- Transport the moments from the start of the step on the
            //  fluxes set, then compute the fields of the phase from the
            //  nodes
            void advect();

            //- Integrate the sources of the moments, take the velocities of
            //  the nodes they leave as those of the momentum equations,
            //  then compute the fields of the phase from the nodes
            void integrateSources();

            //- Rebuild the moments from the nodes, whose velocities the
            //  momentum equations have set, then compute the fields of the
            //  phase from them
            void correctMoments();

            //- Relax the velocity moments towards one velocity for all
            //  sizes, the mean of the mass, by the share given of the gas
            //  that is the phase itself, and invert the moments
            void flattenVelocities(const volScalarField& share);

            //- Add the work of the pressure along the paths of the nodes
            //  over the step to their enthalpies, and take their
            //  temperatures from them
            void integratePressureWork();

            //- Volume fraction the work of the pressure gives a node per unit
            //  change of the pressure along its path, alpha_i beta_i/(rho_i
            //  Cp_i) [1/Pa]; zero where the bubbles carry no enthalpy
            tmp<volScalarField> pressureWorkVolume(const label nodei) const;

            //- Effective heat transfer coefficients of the nodes over the
            //  step, w_i m_i Cp_i (1 - exp(-lambda_i dt))/dt, from their
            //  coefficients K_i [W/m^3/K]
            PtrList<volScalarField> heatExchangeCoefficients
            (
                const PtrList<volScalarField>& Ks
            ) const;

            //- Share by which every node relaxes towards the temperature of
            //  the phase around it over the step, Keff_i dt/(w_i m_i Cp_i) on
            //  the nodes as they are; zero where the node exchanges nothing
            PtrList<volScalarField> heatExchangeShares
            (
                const PtrList<volScalarField>& Keffs
            ) const;

            //- Shares of the mass of every species that dissolves the nodes
            //  give up over the step, and the source S_j - K_j Y_L,j the
            //  liquid takes implicitly [kg/m^3/s]
            void massTransferShares
            (
                const PtrList<volScalarField>& Ks,
                const PtrList<volScalarField>& solubilities,
                const labelList& gasSpecies,
                const volScalarField& rhoL,
                PtrList<volScalarField>& S,
                PtrList<volScalarField>& K
            );

            //- The same with a factor of every node on the coefficient of
            //  every species, for the enhancement by a reaction in the film
            //  and the gas side in series; an empty list is no factor
            void massTransferShares
            (
                const PtrList<volScalarField>& Ks,
                const List<PtrList<volScalarField>>& enhancements,
                const PtrList<volScalarField>& solubilities,
                const labelList& gasSpecies,
                const volScalarField& rhoL,
                PtrList<volScalarField>& S,
                PtrList<volScalarField>& K
            );

            //- Take from the nodes what the liquid took and remove the nodes
            //  below the mass of a bubble of diameter minD; return the mass
            //  the liquid receives [kg/m^3/s]
            tmp<volScalarField> exchangeMass
            (
                const PtrList<volScalarField>& YL,
                const volScalarField& rhoL,
                const scalarList& dHc,
                volScalarField& enthalpy,
                PtrList<volScalarField>& removed
            );

            //- Evaporate the solvent of the liquid into every node, or
            //  condense it, limited by the gas side; return the mass the
            //  liquid receives [kg/m^3/s]
            tmp<volScalarField> evaporate
            (
                const label jv,
                const volScalarField& cvStar,
                const volScalarField& TL,
                const PtrList<volScalarField>& blendWeights,
                const scalar Sh,
                const scalar Sc,
                const scalar dHc,
                volScalarField& enthalpy
            );

            //- Evaporate the solvent into every node, or condense it, at the
            //  interface temperature of its energy balance; return the mass
            //  the liquid receives [kg/m^3/s]
            tmp<volScalarField> evaporateThermal
            (
                const label jv,
                const std::function<scalar(scalar)>& pSat,
                const std::function<scalar(scalar)>& TSat,
                const volScalarField& xs,
                const volScalarField& TL,
                const volScalarField& CL,
                const volScalarField& ML,
                const PtrList<volScalarField>& KLs,
                const PtrList<volScalarField>& KGs,
                const scalar Sh,
                const scalar Sc,
                const basicSpecieMixture& liquidComposition,
                const label solvent,
                const scalar dHc,
                volScalarField& enthalpy,
                volScalarField& dmdtdp,
                volScalarField& Ti,
                PtrList<volScalarField>& keptShares
            );

            //- Add to the moments the nuclei the liquid forms over the step,
            //  N [1/m^3/s] of mass m, enthalpy h and velocity U, of the species
            //  named; then invert the moments and compute the fields
            void nucleate
            (
                const volScalarField& N,
                const volScalarField& m,
                const word& species,
                const volScalarField& h,
                const volVectorField& U
            );

            //- Smallest diameter of the bubbles, below which a node is
            //  removed
            const dimensionedScalar& minD() const
            {
                return minD_;
            }

            //- Largest diameter of the bubbles
            const dimensionedScalar& maxD() const
            {
                return maxD_;
            }

            //- Whether the dictionary gives the Schmidt number of a species
            //  in the gas
            bool hasSc(const word& species) const
            {
                return Sc_.found(species);
            }

            //- Schmidt number nu/D of a species in the gas; stops if the
            //  dictionary of the phase does not give it
            scalar Sc(const word& species) const;

            //- Whether the gas of the bubbles reacts
            bool reacting() const
            {
                return chemistry_.valid();
            }

            //- React the gas of every node over the step, on its own, and
            //  rebuild the moments from the nodes; nothing where the gas
            //  does not react
            void react();

            //- Add the heat Q [W/m^3] to the nodes over the step, the same
            //  per unit mass to each, no node taken past the temperature Tmax;
            //  return the heat the nodes do not take or give
            tmp<volScalarField> heatNodes
            (
                const volScalarField& Q,
                const volScalarField& Tmax
            );

            //- Relax every node by its share towards its enthalpy at the
            //  temperature Tc of the phase around it, rebuild the moments and
            //  return the heat the nodes received [W/m^3]
            tmp<volScalarField> exchangeHeat
            (
                const PtrList<volScalarField>& shares,
                const volScalarField& Tc
            );

            //- Compute the fields of the phase from the nodes
            void correct();

            //- Evaluate the boundary moments again by their conditions and
            //  invert them, then compute the fields of the phase
            void refreshBoundaryNodes();

            //- Viscosity and conductivity of every node at its own state,
            //  with nodeTransport: the thermo of the phase evaluated in the
            //  state of every node in turn, then given back its own
            void correctNodeTransport();


    // Member Operators

        //- No copy assignment
        void operator=(const dispersedPhase&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
