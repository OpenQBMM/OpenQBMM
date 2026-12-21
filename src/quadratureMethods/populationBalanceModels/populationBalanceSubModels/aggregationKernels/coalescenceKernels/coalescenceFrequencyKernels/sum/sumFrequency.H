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
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceFrequencyKernels::sum

Description
    The sum of the frequencies of a list of collision kernels, each
    selected by the frequency entry of its own sub-dictionary of the
    frequencies list, which carries its coefficients (sigma, C1, ...):

    \f[
        \omega = \sum_k \omega_k
    \f]

    Collisions by independent mechanisms add, as those of small bubbles by
    the strain of the viscous subrange (SaffmanTurner) and by the
    difference of their velocities (shearRate); a coalescence kernel holds
    one frequency, which this one makes a sum. Every member takes the
    properties of the continuous phase through update.

    \vartable
        \omega_k     |  Frequency of the collisions of the member k [m3/s]
    \endvartable

    The keyword is shared with the aggregationKernel sum of Golovin,
    \f$(\xi_i + \xi_j)\f$, which is a kernel of another table: here sum
    is a frequency of a coalescence aggregation kernel.

Usage
    \verbatim
    aggregationKernel
    {
        aggregationKernel   coalescence;
        continuousPhase     water;
        frequency           sum;
        frequencies
        (
            { frequency SaffmanTurner; }
            { frequency shearRate; }
        );
        efficiency          constant;
        Ceff                0.5;
        sigma               0.07;
    }
    \endverbatim

SourceFiles
    sumFrequency.C

\*---------------------------------------------------------------------------*/

#ifndef sumFrequency_H
#define sumFrequency_H

#include "coalescenceFrequencyKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceFrequencyKernels
{

/*---------------------------------------------------------------------------*\
                            Class sum Declaration
\*---------------------------------------------------------------------------*/

class sum
:
    public coalescenceFrequencyKernel
{
    // Private data

        //- The frequencies summed
        PtrList<coalescenceFrequencyKernel> frequencies_;


public:

    //- Runtime type information
    TypeName("sum");


    // Constructors

        //- Construct from components
        sum
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~sum();


    // Member Functions

        //- Take what every member reads itself at the start of the step
        virtual void preUpdate();

        //- Whether any of the members reads the continuous phase
        virtual bool requiresUpdate() const;

        //- Take the properties of the continuous phase of the step in
        //  every member
        virtual void update
        (
            const fluidThermo& thermo,
            const turbulenceModel& turb
        );

        //- The sum of the frequencies of the members
        virtual scalar omega
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace coalescenceFrequencyKernels
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
