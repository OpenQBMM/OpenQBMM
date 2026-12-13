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
    Foam::mixingSubModels::reactionModels::chemistry

Description
    Chemistry of OpenFOAM integrated in every environment of the mixture
    fraction.

    The compositions conditioned on the mixture fraction are the mass
    fractions of the species of the reacting thermo, in the order of its
    species list: the quadrature carries one composition per species. The
    thermophysical properties, the reactions and chemistryProperties are
    those of a reacting solver.

    Every environment i reacts as one cell of a reacting solver, on its own
    state: the concentrations
    \f[
        c_{ij} = \frac{\rho_i Y_{ij}}{W_j},
    \f]
    its temperature \f$T_i\f$ and the pressure p of the cell, with
    \f$\rho_i\f$ the density at \f$(p, T_i, Y_i)\f$. The ODE solver of
    odeCoeffs in chemistryProperties, whatever the chemistry solver
    chemistryType selects, advances this state over the time step on the
    derivatives of the chemistry model of OpenFOAM, at constant pressure and
    with no heat exchanged, so that the reaction conserves the enthalpy of
    the environment. Every environment keeps its own chemical time step,
    started at initialChemicalTimeStep and bounded by maxChemicalTimeStep;
    an environment below Treact does not react. The mass fractions after
    the integration are the concentrations normalised by the mass they
    carry.

    The temperature of an environment is the closure selected by
    temperature:
    - isothermal: the temperature of the cell, held while the environment
      reacts, so that the heat of reaction changes nothing;
    - linearEnthalpy: the temperature at which the composition has the
      enthalpy linear in the mixture fraction between the streams at
      xi = 0 and xi = 1, which is the enthalpy mixing alone gives with
      adiabatic walls, no radiation and equal diffusivities of heat and
      species;
    - conditionalEnthalpy: the temperature at which the composition has the
      enthalpy of the node, the last scalar of the distribution, conditioned
      on the mixture fraction and transported and mixed with the
      compositions.
    The enthalpy is absolute, so the heat of reaction raises the
    temperature.

    Where a fast reaction makes the compositions piecewise linear in the
    mixture fraction, the conditional means that reproduce the moments can
    give a node negative mass fractions. The atoms and the enthalpy of such
    a node, linear in the mixture fraction, are exact; its progress of
    reaction is not. Before it reacts, the node is projected onto the
    compositions the reactions allow, by the smallest change in the span of
    the reactions that leaves no species negative:
    \f[
        \min_z |z|^2
        \quad \mathrm{with} \quad
        Y_j + \sum_k B_{kj} z_k \ge 0,
    \f]
    where \f$B_k\f$ is an orthonormal basis of the changes of composition
    of the reactions of the mechanism, read from the chemistry model. The
    mixture fraction, the weight, the atoms and the enthalpy of the node are
    unchanged; with one reaction the projection is the clamp of the progress
    variable. The compositions of this model are not clipped by the
    inversion.

    A cell in which, after the projection, a mass fraction is below
    -unusableTolerance or their sum differs from one by more than
    unusableTolerance has ill-conditioned conditional means: every node of
    the cell takes the mean composition of the cell, and its mean enthalpy
    where the enthalpy is carried. The means, which are moments, are kept.
    unusableTolerance is a numerical choice, 1e-3 by default, above the
    error of the conditional means of a well-conditioned cell.

    After the reaction the moments are rebuilt from the nodes and the thermo
    receives the mean state of the cell: the mass fractions weighted by the
    nodes, the mean temperature of the environments, which isothermal
    environments hold at the temperature of the cell, and its enthalpy at
    the mean composition. The boundary conditions of the enthalpy are
    evaluated from this state, so that the boundaries of the thermo follow
    the cells as with an energy equation. A thermo that holds its density
    takes the mean density of the environments,
    \f[
        \frac{1}{\rho} = \frac{\sum_i w_i/\rho_i}{\sum_i w_i},
    \f]
    since the weights are fractions of the mass of the fluid. With the
    chemistry switched off the environments do not react, and the mean state
    is still given to the thermo.

    The temperature of every environment is the registered field
    T.\<node name\>, as T.node0.mixing, not written with the time directories.
    The debug switch chemistry prints the state of every environment before
    and after it reacts.

Usage
    The case needs a thermo with a reactingMixture, its reactions and thermo
    files, and chemistryProperties. The model reads:
    \verbatim
    reaction
    {
        reactionModel       chemistry;
        temperature         linearEnthalpy;     // isothermal | linearEnthalpy
                                                // | conditionalEnthalpy
        unusableTolerance   1e-3;               // optional
        streams                                 // with linearEnthalpy
        {
            xi0 { T 293; Y { O2 0.23; N2 0.77; } }
            xi1 { T 293; Y { CH4 1; } }
        }
    }
    \endverbatim

    The mass fractions of a stream are given by species name, those not
    given are zero, and they sum to one.

Note
    A cell costs n times the cost of a cell of reactingFoam with the same
    mechanism and ODE solver, n the number of nodes.

SourceFiles
    chemistry.C

\*---------------------------------------------------------------------------*/

#ifndef chemistry_H
#define chemistry_H

#include "reactionModel.H"
#include "basicThermo.H"
#include "basicSpecieMixture.H"
#include "basicChemistryModel.H"
#include "ODESystem.H"
#include "ODESolver.H"
#include "Enum.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace mixingSubModels
{
namespace reactionModels
{

/*---------------------------------------------------------------------------*\
                          Class chemistry Declaration
\*---------------------------------------------------------------------------*/

class chemistry
:
    public reactionModel
{
public:

    //- How the temperature of an environment is found
    enum class temperatureClosure
    {
        isothermal,
        linearEnthalpy,
        conditionalEnthalpy
    };

    //- Names of the temperature closures
    static const Enum<temperatureClosure> temperatureClosureNames;


private:

    // Private classes

        //- The ODE system of the chemistry model with its temperature
        //  held: the state of an environment that reacts at the
        //  temperature it is given
        class isothermalSystem
        :
            public ODESystem
        {
            //- The system of the chemistry model
            const ODESystem& system_;

            //- Index of the temperature in the state
            const label TIndex_;

        public:

            //- Construct from the system and the index of its temperature
            isothermalSystem(const ODESystem& system, const label TIndex)
            :
                system_(system),
                TIndex_(TIndex)
            {}

            //- Number of equations
            virtual label nEqns() const
            {
                return system_.nEqns();
            }

            //- The derivatives of the system, none for the temperature
            virtual void derivatives
            (
                const scalar x,
                const scalarField& y,
                scalarField& dydx
            ) const;

            //- The Jacobian of the system, the temperature depending on
            //  nothing
            virtual void jacobian
            (
                const scalar x,
                const scalarField& y,
                scalarField& dfdx,
                scalarSquareMatrix& dfdy
            ) const;
        };


    // Private data

        //- The thermo of the case, which owns the species
        basicThermo& thermo_;

        //- The composition of the thermo: species, their data and fields
        basicSpecieMixture& composition_;

        //- The chemistry model of OpenFOAM, built on the thermo
        autoPtr<basicChemistryModel> chemistry_;

        //- The chemistry model as the ODE system of the state of an
        //  environment: its concentrations, temperature and pressure
        const ODESystem& system_;

        //- The temperature closure
        const temperatureClosure temperature_;

        //- That system with its temperature held, for isothermal
        //  environments
        autoPtr<isothermalSystem> isothermalSystem_;

        //- The ODE solver of odeCoeffs, integrating the system the closure
        //  calls for
        autoPtr<ODESolver> odeSolver_;

        //- Temperature of the stream at xi = 0
        scalar T0_;

        //- Composition of the stream at xi = 0
        scalarField Y0_;

        //- Temperature of the stream at xi = 1
        scalar T1_;

        //- Composition of the stream at xi = 1
        scalarField Y1_;

        //- How far below zero a mass fraction may be left by the
        //  projection, and how far from one their sum, before the nodes of
        //  the cell are taken as unusable
        const scalar unusableTolerance_;

        //- Temperature below which an environment does not react
        const scalar Treact_;

        //- Initial estimate of the chemical time step
        const scalar deltaTChemIni_;

        //- Largest chemical time step
        const scalar deltaTChemMax_;

        //- Estimate of the chemical time step of every environment of
        //  every cell
        List<scalarField> subDeltaT_;

        //- The temperature of every environment
        PtrList<volScalarField> T_;

        //- The state of an environment: concentrations, temperature and
        //  pressure
        scalarField cTp_;

        //- The composition of an environment
        scalarField Y_;

        //- Weighted negative mass the clamp after the projection removes
        //  in a time step, for the debug output
        scalar debugNegative_;

        //- Most negative mass fraction the clamp removes in a time step
        scalar debugWorstNegative_;

        //- Weighted departure of the sum of the mass fractions from one
        //  in a time step, for the debug output
        scalar debugSum_;

        //- An orthonormal basis of the changes of composition the
        //  reactions of the mechanism make, in mass fractions
        List<scalarField> reactionBasis_;

        //- For every species, how much of that basis moves it: the squared
        //  norm of its components, zero for a species no reaction touches
        scalarField speciesMobility_;


    // Private member functions

        //- The composition of a thermo that has species
        static basicSpecieMixture& compositionOf(basicThermo& thermo);

        //- The chemistry model of OpenFOAM for the thermo
        static autoPtr<basicChemistryModel> newChemistry(basicThermo& thermo);

        //- The chemistry model as an ODE system
        static const ODESystem& systemOf(const basicChemistryModel& model);

        //- The changes of composition of the reactions of the chemistry
        //  model, if it is the one of OpenFOAM for this thermo: for every
        //  reaction, the mass of every species it makes per unit of its
        //  progress
        template<class ReactionThermo, class ThermoType>
        bool readReactions
        (
            const basicChemistryModel& model,
            List<scalarField>& directions
        ) const;

        //- Build the basis of the changes of composition of the mechanism
        void setReactionBasis();

        //- Read a stream: its temperature and its composition by species
        void readStream
        (
            const dictionary& dict,
            scalar& T,
            scalarField& Y
        ) const;

        //- Absolute enthalpy of a composition [J/kg]
        scalar enthalpy
        (
            const scalarField& Y,
            const scalar p,
            const scalar T
        ) const;

        //- Heat capacity at constant pressure of a composition [J/kg/K]
        scalar Cp
        (
            const scalarField& Y,
            const scalar p,
            const scalar T
        ) const;

        //- Density of a composition [kg/m3]
        scalar density
        (
            const scalarField& Y,
            const scalar p,
            const scalar T
        ) const;

        //- Temperature of an environment by the closure, from its
        //  mixture fraction, its composition and the enthalpy its node
        //  carries, which only conditionalEnthalpy reads
        scalar nodeTemperature
        (
            const scalar xi,
            const scalarField& Y,
            const scalar hNode,
            const scalar Tcell,
            const scalar p
        ) const;


public:

    //- Runtime type information
    TypeName("chemistry");


    // Constructors

        //- Construct from components
        chemistry
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const label nCompositions
        );


    //- Destructor
    virtual ~chemistry();


    // Member Functions

        //- The temperature closure
        temperatureClosure temperature() const
        {
            return temperature_;
        }

        //- True: the model projects the compositions of the nodes onto
        //  those the reactions allow
        virtual bool projects() const
        {
            return true;
        }

        //- Project a composition with negative mass fractions by the
        //  smallest change along the reactions that leaves none negative;
        //  return whether the composition was changed
        bool project(scalarField& Y) const;

        //- The temperature of every environment
        const PtrList<volScalarField>& T() const
        {
            return T_;
        }

        //- Whether the chemistry of the case is on
        virtual bool reacts() const;

        //- React every environment of every cell over the time step of
        //  the case, rebuild the moments and write the mean state of the
        //  cell to the thermo
        virtual void react(velocityQuadratureApproximation& quadrature);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace reactionModels
} // End namespace mixingSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
