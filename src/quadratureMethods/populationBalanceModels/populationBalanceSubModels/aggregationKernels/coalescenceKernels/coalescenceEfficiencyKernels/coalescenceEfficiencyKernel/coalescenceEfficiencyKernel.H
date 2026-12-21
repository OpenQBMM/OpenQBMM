/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2026 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceEfficiencyKernel

Description
    Abstract class of the coalescence efficiency kernels.

SourceFiles
    coalescenceEfficiencyKernel.C

\*---------------------------------------------------------------------------*/

#ifndef coalescenceEfficiencyKernel_H
#define coalescenceEfficiencyKernel_H

#include "turbulentFluidThermoModel.H"
#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"
#include <functional>
#include "fvc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
                    Class coalescenceEfficiencyKernel Declaration
\*---------------------------------------------------------------------------*/

class coalescenceEfficiencyKernel
{
protected:

    // Protected data

        //- Dictionary
        const dictionary& dict_;

        //- Mesh
        const fvMesh& mesh_;


public:

    //- Runtime type information
    TypeName("coalescenceEfficiencyKernel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        coalescenceEfficiencyKernel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        ),
        (dict, mesh, continuousPhase)
    );


    // Constructors

        //- Construct from components
        coalescenceEfficiencyKernel
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );

        //- Disallow default bitwise copy construct
        coalescenceEfficiencyKernel
        (
            const coalescenceEfficiencyKernel&
        ) = delete;


    // Selectors

        //- Select the efficiency kernel of the dictionary
        static autoPtr<coalescenceEfficiencyKernel> New
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~coalescenceEfficiencyKernel();


    // Member Functions

        //- Take the rate of growth of the particles of the population
        //  balance [m/s], from their diameter and the cell; nothing by
        //  default
        virtual void setGrowthRate
        (
            const std::function<scalar(const scalar, const label)>&
        )
        {}

        //- Take what the kernel reads itself at the start of the step
        virtual void preUpdate()
        {}

        //- Whether update reads the continuous phase; the coalescence
        //  kernel looks up its thermo and turbulence model only where its
        //  frequency or efficiency requires it. True by default
        virtual bool requiresUpdate() const
        {
            return true;
        }

        //- Take the properties of the continuous phase of the step
        virtual void update
        (
            const fluidThermo& thermo,
            const turbulenceModel& turb
        )
        {}

        //- Efficiency of coalescence of two bubbles [-]
        virtual scalar Pc
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli
        ) const = 0;

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const coalescenceEfficiencyKernel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
