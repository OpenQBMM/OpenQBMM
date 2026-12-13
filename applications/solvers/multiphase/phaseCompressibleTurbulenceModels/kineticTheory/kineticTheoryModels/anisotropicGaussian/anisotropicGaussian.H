/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2017-2026 Alberto Passalacqua
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::denseAG::kineticTheoryModels::anisotropicGaussian
Description
    Anisotropic Gaussian kinetic theory model of a particle phase.

    The velocity distribution of the particles is an anisotropic Gaussian of
    mean U and covariance \f$ \Theta I - \Sigma \f$. The particle flux is
    split in two parts: a fraction \f$ h_2 \f$, given by a run-time selected
    fluxSplittingFunction, is carried by the hydrodynamic transport of the
    two-fluid equations; the rest, \f$ 1 - h_2 \f$, by the kinetic transport
    of the moments of the distribution (AGmomentTransportModel). The
    granular temperature \f$ \Theta \f$ and the stress \f$ \Sigma \f$
    solve transport equations with production by the mean shear, collisional
    dissipation and the exchange with the fluid by drag; the particle
    viscosity and conductivity are weighted by \f$ h_2 \f$.

    References
    \verbatim
        "Euler-Euler anisotropic Gaussian mesoscale simulation of homogeneous
        cluster-induced gas-particle turbulence"
        B Kong, R O Fox, H Feng, J Capecelatro, R Patel, O Desjardins
        AIChE Journal
        Volume 63, Issue 7, Pages 2630-2643, 2017

        "A solution algorithm for fluid-particle flows across all flow
        regimes"
        B Kong, R O Fox
        Journal of Computational Physics
        Volume 344, Pages 575-594, 2017
    \endverbatim

SourceFiles
    anisotropicGaussian.C

\*---------------------------------------------------------------------------*/

#ifndef anisotropicGaussian_H
#define anisotropicGaussian_H

#include "fvMatrix.H"
#include "phaseModel.H"
#include "dragModel.H"
#include "frictionalStressModel.H"
#include "radialModel.H"
#include "AGmomentTransportModel.H"
#include "kineticTheoryModel.H"
#include "fluxSplittingFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace kineticTheoryModels
{

/*---------------------------------------------------------------------------*\
                           Class anisotropicGaussian Declaration
\*---------------------------------------------------------------------------*/
class anisotropicGaussian
:
    public kineticTheoryModel
{
    // Private data

        //- Prandtl number of the granular temperature
        dimensionedScalar alphaTheta_;

        //- Prandtl number of the stress Sigma
        dimensionedScalar alphaSigma_;

        //- Modified coefficient of restitution
        dimensionedScalar eta_;

        //- Flux splitting function
        autoPtr<fluxSplittingFunction> h2Function_;

        //- Fraction h2 of the flux carried by the hydrodynamic transport
	    volScalarField  h2Fn_;

        //- Particle frictional pressure
        volScalarField PsFric_;

        //- Granular stress, the anisotropic part of the velocity covariance
        volSymmTensorField Sigma_;

        //- Kinetic transport of the moments
		AGmomentTransportModel AGtransport_;


    // Private Member Functions

        //- Update the flux splitting fraction h2
        void updateh2Fn();


public:

    //- Runtime type information
    TypeName("anisotropicGaussian");

    // Constructors

        //- Construct from components
        anisotropicGaussian
        (
            const dictionary& dict,
            const phaseModel& phase
        );


    //- Destructor
    ~anisotropicGaussian();

    // Return functions

        //- Return granular stress tensor
        virtual tmp<volSymmTensorField> Sigma() const;


    // Member Functions

        //- Update kinetic theory quantities
        virtual void solve
        (
            const volScalarField& beta,
            const volScalarField& alpha,
            const volTensorField& gradU,
            const volSymmTensorField D
        );

        //- Transport the moments by the kinetic part of the flux
        virtual void transportMoments();

        //- Return the largest speed of the quadrature nodes [m/s]
        virtual scalar maxUxDx() const;

        //- Return the fraction h2 of the flux carried by the hydrodynamic
        //  transport
        virtual tmp<volScalarField> h2() const;

        //- Return the face interpolate of h2
        virtual tmp<surfaceScalarField> h2f() const;

        //- Return the rate of change of the volume fraction due to the
        //  kinetic transport [1/s]
        virtual tmp<volScalarField> ddtAlphaDilute() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace kineticTheoryModels
} // End namespace denseAG
} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
