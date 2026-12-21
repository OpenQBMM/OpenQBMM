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
    Foam::populationBalanceSubModels::turbulentShear

Description
    Shear rate of the smallest eddies of a turbulent continuous phase,

    \f[
        \dot{\gamma} = \sqrt{\frac{\epsilon}{\nu}},
    \f]

    to which the particles smaller than the Kolmogorov scale are subject. The
    kernels of the population balance that read it hold one of these.

    The dissipation rate is that of the turbulence model of the continuous
    phase, compressible or not. The viscosity is that of its thermophysical
    model, or of the turbulence model where there is none. Each can be given
    in the dictionary of the kernel instead, as the mean dissipation rate of
    a stirred vessel described by one cell.

    \table
        Property     | Description                          | Required | Default
        epsilon      | Dissipation rate [m^2/s^3]           | no       |
        nu           | Kinematic viscosity [m^2/s]          | no       |
        rho          | Density of the continuous phase [kg/m^3] | no   |
    \endtable

    The density, which only the dynamic viscosity needs, has to be given
    where the continuous phase has no thermophysical model.

SourceFiles
    turbulentShear.C

\*---------------------------------------------------------------------------*/

#ifndef turbulentShear_H
#define turbulentShear_H

#include "dictionary.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                       Class turbulentShear Declaration
\*---------------------------------------------------------------------------*/

class turbulentShear
{
    // Private data

        //- Mesh
        const fvMesh& mesh_;

        //- Name of the continuous phase
        const word continuousPhase_;

        //- Dissipation rate, viscosity and density the dictionary gives,
        //  negative where it gives none
        const scalar epsilon0_;
        const scalar nu0_;
        const scalar rho0_;

        //- Whether the density is needed
        const bool needsRho_;

        //- Dissipation rate
        scalarField epsilon_;

        //- Kinematic viscosity
        scalarField nu_;

        //- Density
        scalarField rho_;


    // Private Member Functions

        //- The value of an entry, or -1 where there is none
        static scalar readOptional
        (
            const dictionary& dict,
            const word& name,
            const dimensionSet& dims
        );


public:

    // Constructors

        //- Construct from the dictionary of the kernel, the mesh, the name of
        //  the continuous phase and whether the density is needed
        turbulentShear
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase,
            const bool needsRho = false
        );

        //- Disallow default bitwise copy construct
        turbulentShear(const turbulentShear&) = delete;


    //- Destructor
    ~turbulentShear() = default;


    // Member Functions

        //- Take the properties of the continuous phase as they are
        void update();

        //- Shear rate in a cell [1/s]
        inline scalar rate(const label celli) const
        {
            return sqrt(epsilon_[celli]/nu_[celli]);
        }

        //- Dynamic viscosity in a cell [Pa s]
        inline scalar mu(const label celli) const
        {
            return rho_[celli]*nu_[celli];
        }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const turbulentShear&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
