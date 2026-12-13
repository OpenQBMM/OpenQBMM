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
    Foam::denseAG::AGmomentTransportModel

Description
    Kinetic transport of the moments of order zero, one and two of the
    velocity distribution of a particle phase, approximated by an anisotropic
    Gaussian.

    In each cell the distribution, of mean velocity U and covariance tensor
    P, is represented by a tensor-product Hermite quadrature. The flux of the
    moments through a face is the sum over the nodes of the upwind node
    fluxes of the owner and neighbour reconstructions, multiplied by
    \f$ 1 - h_2 \f$, where \f$ h_2 \f$ is the fraction of the flux carried
    by the hydrodynamic transport. The moments advance by an explicit
    two-stage (midpoint) step. At a wall the nodes are reflected with the
    wall restitution coefficient. The volume fraction, the mean velocity, the
    granular temperature \f$ \Theta = \mathrm{tr}(P)/3 \f$ and the stress
    \f$ \Sigma = \Theta I - P \f$ are updated from the transported
    moments.

    The diagonal of P is bounded below by SMALL and the granular temperature
    is bounded to [0, 100] m^2/s^2, as numerical choices.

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
    AGmomentTransportModel.C

\*---------------------------------------------------------------------------*/

#ifndef AGmomentTransportModel_H
#define AGmomentTransportModel_H

#include "scalar.H"
#include "vector.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "hermiteQuadrature.H"
#include "phaseModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{

/*---------------------------------------------------------------------------*\
                Class AGmomentTransportModel Declaration
\*---------------------------------------------------------------------------*/

class AGmomentTransportModel
{
    // Private data

        //- Constant reference to the mesh
        const fvMesh& mesh_;

        //- Constant reference to the phase model
        const phaseModel& phase_;

        //- Reference to the particle volume fraction
        volScalarField& alphap_;

        //- Reference to the particle velocity
        volVectorField& Up_;

        //- Reference to the particle granular temperature
        volScalarField& Theta_;

        //- Reference to the particle stress tensor Sigma
        volSymmTensorField& Sigma_;

        //- Velocity covariance tensor P [m^2/s^2]
        volSymmTensorField Pp_;

        //- Hermite quadrature
        hermiteQuadrature hq_;

        //- Quadrature weights, multiplied by the volume fraction
        PtrList<volScalarField> weights_;

        //- Quadrature abscissae [m/s]
        PtrList<volVectorField> abscissae_;

        //- Wall restitution coefficient
        const scalar ew_;

        //- Wall specularity coefficient
        const scalar phiw_;

        //- Unit face field selecting the owner side in reconstructions
        surfaceScalarField own_;

        //- Face field of -1 selecting the neighbour side in reconstructions
        surfaceScalarField nei_;

        //- Zero order moment flux
        surfaceScalarField F0_;

        //- First order moment flux
        surfaceVectorField F1_;

        //- Second order moment flux
        surfaceSymmTensorField F2_;

        //- Extent of each cell along x, y and z [m]
        volVectorField pDxyz_;

        //- Time derivative of volume fraction due to dilute advection
        volScalarField ddtAlphaDilute_;


    // Private member functions

        //- Compute the moment fluxes
        void calcMomentFluxes
        (
            const surfaceScalarField& h1f
        );


public:

    // Constructors

        //- Construct from components
        AGmomentTransportModel
        (
            const fvMesh& mesh,
            const dictionary& dict,
			const phaseModel& phase,
            volScalarField& Theta,
            volSymmTensorField& Sigma
        );

        //- Disallow default bitwise copy construct
        AGmomentTransportModel(const AGmomentTransportModel&) = delete;

        //- Destructor
        virtual ~AGmomentTransportModel();


    // Member Functions

        //- Solve moment transport
        void solve
        (
            const surfaceScalarField& h2f
        );

        //- Returns const access to time derivative of volume fraction in
        //  dilute advection
        const volScalarField& ddtAlphaDilute() const
        {
            return ddtAlphaDilute_;
        }

        //- Return the largest, over the cells and the nodes, of the sum over
        //  the directions of |u_i|/dx_i, the kinetic Courant number per unit
        //  time step [1/s]
        scalar maxUxDx() const;
        

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const AGmomentTransportModel&) = delete;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace denseAG
} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
