/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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
    Foam::PDFTransportModels::populationBalanceModels::
    univariatePopulationBalance

Description
    Solve a univariate population balance equation with the extended quadrature
    method of moments.

    The sources of aggregation, breakup, growth and nucleation are the rates
    of change of the share of the particles in each moment, x^k for number
    densities and v x^k for volume fractions, v = pi d^3/6 the volume of a
    particle (quadratureNode); nuclei, formed at the rate J with the size
    x_0 of the nucleation model, add J c x_0^(k + q).

    With a dictionary soluteExchange, the particles are crystals and take
    from the solute, or return to it, the mass that growth, nucleation and
    dissolution give them (soluteExchange). The size is then a length, the
    weights are number densities and the third moment is in the set.

    Particles that shrink are removed with the node that describes them, once
    its diameter falls below minD, and their mass goes to the solute where
    there is one. No local step of the integration is longer than a quarter
    of the time d/|G| in which a node of diameter d would vanish at its rate
    G, so that no node passes from above minD to zero in one step. Without
    minD, 0 by default, the moments of particles that vanish are wrong from
    then on, whether the integration stops the run or not.

    The number of particles removed is accurate to the tolerance of the
    integration, and less so the more nodes there are.

    The entry minD needs growth, with minAbscissa 0, a length as the first
    coordinate and number densities as weights, the nodes the moments of the
    size determine, one for two moments, and the sources integrated with
    solveOde on. In the moments of a volume or of a mass, and in those of
    volume fractions, the share of the particles about to vanish is below the
    error of the integration, and their size is not known.

SourceFiles
    univariatePopulationBalance.C

\*---------------------------------------------------------------------------*/

#ifndef univariatePopulationBalance_H
#define univariatePopulationBalance_H

#include "univariatePDFTransportModel.H"
#include "populationBalanceModel.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "growthModel.H"
#include "diffusionModel.H"
#include "nucleationModel.H"
#include "soluteExchange.H"
#include "realizableOdeSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

/*---------------------------------------------------------------------------*\
                Class univariatePopulationBalance Declaration
\*---------------------------------------------------------------------------*/

class univariatePopulationBalance
:
    public univariatePDFTransportModel,
    public populationBalanceModel,
    protected realizableOdeSolver<volScalarMoment, volScalarNode>
{
protected:

    typedef realizableOdeSolver<volScalarMoment, volScalarNode> odeType;

    // Protected data

        //- Switch indicating the status of the aggregation model
        Switch aggregation_;

        //- Switch indicating the status of the breakup model
        Switch breakup_;

        //- Switch indicating the status of the growth model
        Switch growth_;

        //- Switch indicating the status of the nucleation model
        Switch nucleation_;

        //- Aggregation kernel model
        autoPtr
        <
            Foam::populationBalanceSubModels::aggregationKernel
        > aggregationKernel_;

        //- Breakup kernel model
        autoPtr
        <
            Foam::populationBalanceSubModels::breakupKernel
        > breakupKernel_;

        //- Growth model function
        autoPtr
        <
            Foam::populationBalanceSubModels::growthModel
        > growthModel_;

        //- Diffusion model
        autoPtr
        <
            Foam::populationBalanceSubModels::diffusionModel
        > diffusionModel_;

        //- Nucleation model
        autoPtr
        <
            Foam::populationBalanceSubModels::nucleationModel
        > nucleationModel_;

        //- Exchange with the solute, where the dictionary gives one
        autoPtr
        <
            Foam::populationBalanceSubModels::soluteExchange
        > soluteExchange_;

        //- Orders of the third moment of the size alone
        const labelList thirdOrder_;

        //- Diameter below which a node that dissolves is removed [m]
        const scalar minD_;

    // Protected Member Functions

        //- Calculate implicit source terms
        virtual tmp<fvScalarMatrix> implicitMomentSource
        (
            const volScalarMoment& moment
        );

        //- Start the exchange with the solute from the moments transported
        virtual void startMomentSources();

        //- Calculate explicit source terms with realizable ODE solver
        virtual void explicitMomentSource();

        //- Are moments updated due to sources
        virtual bool solveMomentSources() const;

        //- Is the realizable ode solver used to solve sources
        virtual bool solveMomentOde() const;

        //- Set the solute of a cell to that of its moments
        virtual void updateCellMomentSource(const label celli);

        //- Calculate source term for moment equation in the specified cell
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& nodes,
            const label environment
        );


        //- Stop the run if minD is used with a quadrature or an integration
        //  that do not allow it
        void checkMinD(const dictionary& dict) const;

        //- A quarter of the time in which the first node to vanish would, at
        //  its present rate, with minD; no limit without
        virtual scalar maxLocalDt(const label celli) const;

        //- Remove the nodes that shrink below the smallest diameter
        virtual bool removeNodes(const label celli);

        //- Update the fields the kernels read, at the start of a step
        void preUpdateKernels();

        //- Rate of growth of a particle of diameter d in a cell; zero without
        //  growth
        virtual scalar growthRate(const scalar d, const label celli) const;

        //- The moment of the given orders, a fatal error where the set does not
        //  hold it
        const volScalarMoment& moment(const labelList& order) const;

        //- Construct with the size and the coordinates that follow it
        univariatePopulationBalance
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi,
            const List<supportType>& supports
        );


public:

    //- Runtime type information
    TypeName("univariate");


    // Constructors

        //- Construct from components
        univariatePopulationBalance
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    //- Destructor
    virtual ~univariatePopulationBalance();

    // Member Functions

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const;

        //- Return the courant number based on abscissae
        virtual scalar CoNum() const;

        //- Solve population balance equation
        void solve();

        //- Read
        virtual bool readIfModified();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceModels
} // End namespace univariatePDFTransportModel
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
