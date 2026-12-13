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
    Foam::mixingSubModels::mixingKernel

Description
    Abstract class of the mixing kernels. The kernels read k and epsilon of
    any incompressible or compressible turbulence model, and the moments of
    a distribution of any number of dimensions, a distribution of one
    dimension writing the orders of its moments as lists of one.

SourceFiles
    mixingKernel.C

\*---------------------------------------------------------------------------*/

#ifndef mixingKernel_H
#define mixingKernel_H

#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "fvMatrices.H"
#include "fvm.H"
#include "momentFieldSets.H"
#include "mappedListKey.H"
#include "UPtrList.H"
#include "turbulentTransportModel.H"
#include "turbulentFluidThermoModel.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace mixingSubModels
{

/*---------------------------------------------------------------------------*\
                    Class mixingKernel Declaration
\*---------------------------------------------------------------------------*/

class mixingKernel
{
protected:

    // Protected data

        //- Dictionary of the kernel
        const dictionary& dict_;

        //- Mesh
        const fvMesh& mesh_;

        //- Coefficient of the mixing kernel
        const dimensionedScalar Cphi_;

        //- Coefficient of relaxation control
        const dimensionedScalar Cmixing_;

        //- Turbulence model
        const turbulenceModel& flTurb_;

        //- Turbulent kinetic energy of the time step turbulenceTimeIndex_,
        //  a copy of the field of the turbulence model
        mutable tmp<volScalarField> k_;

        //- Turbulent dissipation rate of the time step turbulenceTimeIndex_,
        //  a copy of the field of the turbulence model
        mutable tmp<volScalarField> epsilon_;

        //- Time step k_ and epsilon_ were taken at
        mutable label turbulenceTimeIndex_;

        //- The moment fields the kernel reads
        const UPtrList<const volScalarField>& moments_;

        //- Index from the orders of a moment to its field in moments_
        const mappedListKey momentIndex_;


    // Protected Member Functions

        //- Turbulent kinetic energy
        const volScalarField& k() const;

        //- Turbulent dissipation rate
        const volScalarField& epsilon() const;

        //- Take k and epsilon from the turbulence model, once per time step
        void updateTurbulence() const;

        //- The moment of the given orders in a cell
        scalar moment(const labelList& momentOrder, const label celli) const;

        //- The same moment with the order of one dimension lowered by one
        scalar momentBelow
        (
            const labelList& momentOrder,
            const label dimi,
            const label celli
        ) const;

public:

    //- Runtime type information
    TypeName("mixingKernel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        mixingKernel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const UPtrList<const volScalarField>& moments
        ),
        (dict, mesh, momentOrders, moments)
    );


    // Constructors

        //- Construct from components
        mixingKernel
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const UPtrList<const volScalarField>& moments
        );

        //- Disallow default bitwise copy construct
        mixingKernel(const mixingKernel&) = delete;


    // Selectors

        //- Select the mixing kernel of the dictionary
        static autoPtr<mixingKernel> New
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const UPtrList<const volScalarField>& moments
        );


    //- Destructor
    virtual ~mixingKernel();


    // Member Functions

        //- Mixing source of the moment of the given orders in a cell
        virtual scalar mixingSource
        (
            const labelList& momentOrder,
            const label celli,
            const label environment = 0
        ) const = 0;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const mixingKernel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace mixingSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
