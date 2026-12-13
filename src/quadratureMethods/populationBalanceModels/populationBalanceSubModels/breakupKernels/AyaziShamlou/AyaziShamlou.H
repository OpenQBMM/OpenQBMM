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
    Foam::populationBalanceSubModels::breakupKernels::AyaziShamlou

Description
    Breakup kernel for liquid-solid systems.

    The rate is \f$\sqrt{\epsilon/15\nu}\exp(-\sigma/\tau)\f$: an aggregate
    breaks when the stress of the turbulence around it, \f$\tau = \mu
    \sqrt{\epsilon/\nu}\f$, reaches the strength \f$\sigma\f$ that the van
    der Waals force between its primary particles gives it. The strength
    grows as the aggregate shrinks, through the volume fraction of solid
    within it, \f$(x/d_p)^{d_f - 3}\f$ for a fractal dimension \f$d_f\f$.

    An aggregate of zero size, as that of an empty node, and a fluid at rest
    break nothing: the rate is zero for both.

    Reference
    \verbatim
        "Growth-independent breakage frequency of protein precipitates in
        turbulently agitated bioreactors"
        P Ayazi Shamlou, S Stravrinides, N Titchener-Hooker, M Hoare
        Chemical Engineering Science
        Volume 49, Pages 2647-2656, 1994
    \endverbatim

SourceFiles
    AyaziShamlou.C

\*---------------------------------------------------------------------------*/

#ifndef AyaziShamlou_H
#define AyaziShamlou_H

#include "breakupKernel.H"
#include "turbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{

/*---------------------------------------------------------------------------*\
                    Class AyaziShamlou Declaration
\*---------------------------------------------------------------------------*/

class AyaziShamlou
:
    public breakupKernel
{
private:

    // Private data

        //- Continuous phase name
        const word continuousPhase_;

        //- Hamaker constant
        dimensionedScalar A_;

        //- Fractal dimension of the aggregates
        dimensionedScalar df_;

        //- Distance between primary particles
        dimensionedScalar H0_;

        //- Primary particle size
        dimensionedScalar primarySize_;

        //- Turbulence model
        const turbulenceModel& flTurb_;

        //- Turbulent dissipation rate of the time step turbulenceTimeIndex_,
        //  a copy of the field of the turbulence model
        mutable tmp<volScalarField> epsilon_;

        //- Time step epsilon_ was taken at
        mutable label turbulenceTimeIndex_;

        //- Dynamic viscosity
        const volScalarField& mu_;

        //- Density
        const volScalarField& rho_;


    // Private Member Functions

        //- Turbulent dissipation rate, taken from the turbulence model once
        //  per time step
        const volScalarField& epsilon() const;


public:

        //- Runtime type information
        TypeName("AyaziShamlou");


    // Constructors

        //- Construct from components
        AyaziShamlou
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~AyaziShamlou();


    // Member Functions

        //- Breakup kernel
        virtual scalar Kb
        (
            const scalar& abscissa,
            const label celli,
            const label environment = 0
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace breakupKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
