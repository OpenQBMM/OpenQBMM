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
    coalescenceFrequencyKernels::shearRate

Description
    Coalescence model for droplets of O'Rourke: the droplets a droplet
    sweeps as it moves relative to them, over the cross-section of the
    collision, pi (r_i + r_j)^2 in their radii

    \f[
        \omega = \frac{\pi}{4} \left( d_i + d_j \right)^2 |U_i - U_j|
    \f]

    where

    \vartable
        d_i         |  Diameter of droplet i [m]
        d_j         |  Diameter of droplet j [m]
        U_i         |  Velocity of droplet i [m/s]
        U_j         |  Velocity of droplet j [m/s]
    \endvartable

    References
    \verbatim
        "Collective drop effects on vaporizing liquid sprays"
        P J O'Rourke
        PhD Thesis, Princeton University, 1981

        "Numerical simulation of spray coalescence in an Eulerian framework:
        Direct quadrature method of moments and multi-fluid method"
        R O Fox, F Laurent, M Massot
        Journal of Computational Physics
        Volume 227, Pages 3058-3088, 2008
    \endverbatim

SourceFiles
    shearRateFrequency.C

\*---------------------------------------------------------------------------*/

#ifndef shearRateFrequency_H
#define shearRateFrequency_H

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
                    Class shearRate Declaration
\*---------------------------------------------------------------------------*/

class shearRate
:
    public coalescenceFrequencyKernel
{
public:

        //- Runtime type information
        TypeName("shearRate");


    // Constructors

        //- Construct from components
        shearRate
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~shearRate();


    // Member Functions

        //- False: the kernel reads no field of the continuous phase
        virtual bool requiresUpdate() const
        {
            return false;
        }

        //- The frequency of the collisions of two droplets
        virtual scalar omega
        (
            const scalar& abscissa1,
            const scalar& abscissa2,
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
