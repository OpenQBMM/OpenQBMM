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
    Foam::PDFTransportModels::mixingModels::conditionalMixing

Description
    Mixing and reaction of a mixture fraction and of the compositions
    conditioned on it, carried as a quadrature of conditional means.

    The mixture fraction and the compositions have the support [0, 1]; the
    number of compositions is nCompositions, or the number of species of the
    thermo of the case. With the temperature closure conditionalEnthalpy of
    the reaction model the distribution also carries the absolute enthalpy
    conditioned on the mixture fraction, on R, which no reaction changes.
    The moments are carried by the velocity of the fluid and mixed by the
    mixing kernel. Where the flux is a mass flux the distribution is
    mass-weighted,
    \f[
        \frac{\partial (\rho m)}{\partial t}
      + \nabla \cdot (\rho \mathbf{U} m)
      = \nabla \cdot (\rho \Gamma \nabla m) + \rho S,
    \f]
    with \f$1/\rho = \sum_i w_i/\rho_i\f$ and rho named by rho. The reaction
    model then advances every node over the time step as an environment,
    split from the mixing, and the moments are rebuilt from the nodes.

Usage
    \verbatim
    conditionalMixingCoeffs
    {
        nCompositions   5;              // or the species of the thermo
        mixingKernel    { mixingKernel IEM; Cphi 2; }
        diffusionModel  { mixingDiffusionModel none; }
        reaction        { reactionModel chemistry; ... }    // none if absent
        odeCoeffs       { ... }         // of the realizable ODE solver
    }
    \endverbatim

Note
    With a mass flux the solver solves its continuity equation with that
    flux before the moments.

SourceFiles
    conditionalMixing.C

\*---------------------------------------------------------------------------*/

#ifndef conditionalMixing_H
#define conditionalMixing_H

#include "velocityPDFTransportModel.H"
#include "mixingModel.H"
#include "mixingKernel.H"
#include "mixingDiffusionModel.H"
#include "reactionModel.H"
#include "realizableOdeSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace mixingModels
{

/*---------------------------------------------------------------------------*\
                      Class conditionalMixing Declaration
\*---------------------------------------------------------------------------*/

class conditionalMixing
:
    public velocityPDFTransportModel,
    public mixingModel,
    private realizableOdeSolver<volVelocityMoment, volVelocityNode>
{
    typedef realizableOdeSolver<volVelocityMoment, volVelocityNode> odeType;

    // Private data

        //- Name of the distribution
        const word name_;

        //- The moment fields of the quadrature, as the kernels read them
        UPtrList<const volScalarField> momentFields_;

        //- Mixing kernel
        autoPtr<Foam::mixingSubModels::mixingKernel> mixingKernel_;

        //- Diffusion model
        autoPtr<Foam::mixingSubModels::mixingDiffusionModel> diffusionModel_;

        //- Reaction model
        autoPtr<Foam::mixingSubModels::reactionModel> reactionModel_;


    // Private member functions

        //- Update implicit source terms
        virtual void updateImplicitMomentSource();

        //- Calculate implicit source terms
        virtual tmp<fvScalarMatrix> implicitMomentSource
        (
            const volVelocityMoment& moment
        );

        //- Calculate explicit source terms with realizable ODE solver
        virtual void explicitMomentSource();

        //- Are moments updated due to sources
        virtual bool solveMomentSources() const;

        //- Whether the realizable ODE solver integrates the sources
        virtual bool solveMomentOde() const;

        //- Update explicit source terms
        virtual void updateCellMomentSource(const label celli);

        //- Calculate source term for moment equation in the specified cell
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const velocityQuadratureApproximation& quadrature,
            const label environment
        );


public:

    //- Runtime type information
    TypeName("conditionalMixing");


    // Constructors

        //- Construct from components
        conditionalMixing
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    //- Destructor
    virtual ~conditionalMixing();


    // Member Functions

        //- The number of compositions conditioned on the mixture fraction:
        //  nCompositions of the dictionary, or the species of the thermo
        //  of the case when the dictionary does not give it
        static label nCompositions
        (
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- Whether the distribution carries the enthalpy conditioned on
        //  the mixture fraction: the temperature closure of the reaction
        //  is conditionalEnthalpy
        static bool carriesEnthalpy(const dictionary& dict);

        //- The supports of the dimensions of the distribution: the mixture
        //  fraction and every composition on [0, 1], and the enthalpy,
        //  when it is carried, on the real line
        static List<supportType> supports
        (
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- The reaction model
        const Foam::mixingSubModels::reactionModel& reaction() const
        {
            return reactionModel_();
        }

        //- Return the maximum Courant number ensuring moment realizability
        scalar realizableCo();

        //- Transport and mix the moments, then react the nodes
        void solve();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace mixingModels
} // End namespace PDFTransportModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
