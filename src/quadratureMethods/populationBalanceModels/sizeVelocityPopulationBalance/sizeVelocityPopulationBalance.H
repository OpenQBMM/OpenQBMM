/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2026 Alberto Passalacqua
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
    Foam::PDFTransportModels::populationBalanceModels::sizeVelocityPopulationBalance

Description
    Population balance on the size and the velocity of the particles. The
    moments of the size and of the velocity conditioned on it are
    transported by the velocity population balance this class derives from,
    with its collision model, and this class adds the sources of the size:
    aggregation, breakup, growth and nucleation, each switched on in the
    coefficients dictionary of the model. Each is the rate of change of the
    share of the particles in a moment, x^k for number densities and v x^k
    for volume fractions, v = pi d^3/6 the volume of a particle
    (quadratureNode); nuclei, formed at the rate J with the size x_0 of the
    nucleation model and the velocity of the continuous phase, add
    J c x_0^(k + q) times the velocity to the orders of the moment.

    Where a field sourceShare.\<name\> is registered, \<name\> the name of the
    population balance, the aggregation and breakup sources of every cell
    are multiplied by it: the share of the cell in which the particles are
    dispersed in the phase their kernels are written for. Without the field
    the sources act everywhere.

SourceFiles
    sizeVelocityPopulationBalance.C

\*---------------------------------------------------------------------------*/

#ifndef sizeVelocityPopulationBalance_H
#define sizeVelocityPopulationBalance_H

#include "velocityPopulationBalance.H"
#include "collisionKernel.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "growthModel.H"
#include "diffusionModel.H"
#include "nucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

/*---------------------------------------------------------------------------*\
                Class velocityPopulationBalance Declaration
\*---------------------------------------------------------------------------*/

class sizeVelocityPopulationBalance
:
    public velocityPopulationBalance
{
    // Private data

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

        //- Velocity of the phase the nuclei form out of, held as a
        //  reference to the field of that phase and empty unless
        //  nucleation is used
        tmp<volVectorField> Uc_;

        //- Name of the field of the share of every cell on which the
        //  sources of aggregation and breakup act, sourceShare.\<name\>
        const word sourceShareName_;

        //- The share of every cell on which the sources of aggregation and
        //  breakup act, looked up before they are integrated; null where
        //  the field is not registered, and the sources act everywhere
        const volScalarField* sourceShare_;

        //- Look the share of the sources up
        void lookupSourceShare();

    // Private member functions

//         //- Update explicit collison source terms
//         virtual void updateCellMomentSource(const label celli);

        //- Calculate implicit source terms
        virtual tmp<fvScalarMatrix> implicitMomentSource
        (
            const volVelocityMoment& moment
        );

        //- Calculate explicit source terms with realizable ODE solver
        virtual void explicitMomentSource();

        //- Calculate source term for moment equation in the specified cell
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const velocityQuadratureApproximation& quadrature,
            const label environment = 0
        );


public:

    //- Runtime type information
    TypeName("sizeVelocity");


    // Constructors

        //- Construct from components
        sizeVelocityPopulationBalance
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    //- Destructor
    virtual ~sizeVelocityPopulationBalance();


    // Member Functions

        //- Update the aggregation and breakup kernels from the flow at the
        //  start of the step, then solve as a velocity population balance
        virtual void solve();

        //- Update the aggregation and breakup kernels from the flow as it
        //  is, then integrate the sources as a velocity population balance
        virtual void integrateSources();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceModels
} // End namespace velocityPDFTransportModel
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
