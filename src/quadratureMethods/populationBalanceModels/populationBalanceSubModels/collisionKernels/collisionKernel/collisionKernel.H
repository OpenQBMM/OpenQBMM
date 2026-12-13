/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2018 by Alberto Passalacqua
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
    Foam::populationBalanceSubModels::collisionKernel

Description
    Abstract class for collision kernels.

    The radial distribution function at contact of a monodisperse system
    is that of Torquato: that of Carnahan and Starling up to the freezing
    point \f$\alpha_f = 0.49\f$,

    \f[
        g_0 = \frac{2 - \alpha}{2 (1 - \alpha)^3}
    \f]

    and above it

    \f[
        g_0 = g_0(\alpha_f) \frac{\alpha_c - \alpha_f}{\alpha_c - \alpha}
    \f]

    which diverges at random close packing, \f$\alpha_c = 0.64\f$, with
    \f$\alpha\f$ the volume fraction of the particles. A volume fraction
    at or above packing has no radial distribution and stops the run.

    That of a pair of sizes \f$d_i\f$ and \f$d_j\f$ of a polydisperse
    system is that of Santos et al. on the radial distribution above
    (Kong and Fox, 2020, Eq. 22; Fox et al., 2024, Eq. 46),

    \f[
        g_{ij} = \frac{1}{1 - \alpha}
          + \left(g_0 - \frac{1}{1 - \alpha}\right)
            \frac{2 d_i d_j}{(d_i + d_j) d_{32}}
    \f]

    with \f$d_{32} = \langle d^3 \rangle/\langle d^2 \rangle\f$ the
    Sauter mean diameter of the particles of the cell that collide (those
    of a volume fraction above minM0). With one size it is \f$g_0\f$.

    References
    \verbatim
        "Nearest-neighbor statistics for packings of hard spheres and
        disks"
        S Torquato
        Physical Review E
        Volume 51, Pages 3170-3182, 1995

        "Equation of state for nonattracting rigid spheres"
        N F Carnahan, K E Starling
        The Journal of Chemical Physics
        Volume 51, Pages 635-636, 1969

        "Equation of state of a multicomponent d-dimensional hard-sphere
        fluid"
        A Santos, S B Yuste, M Lopez de Haro
        Molecular Physics
        Volume 96, Pages 1-5, 1999

        "A moment-based kinetic theory model for polydisperse gas-particle
        flows"
        B Kong, R O Fox
        Powder Technology
        Volume 365, Pages 92-105, 2020

        "A kinetic-based model for polydisperse, high-speed, fluid-particle
        flows"
        R O Fox, J W Posey, R W Houim, F Laurent
        International Journal of Multiphase Flow
        Volume 171, Article 104698, 2024
    \endverbatim

SourceFiles
    collisionKernel.C

\*---------------------------------------------------------------------------*/

#ifndef collisionKernel_H
#define collisionKernel_H

#include "dictionary.H"
#include "volFields.H"
#include "fvMatrices.H"
#include "fvm.H"
#include "quadratureApproximations.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class velocityMomentAdvection;

namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                    Class collisionKernel Declaration
\*---------------------------------------------------------------------------*/

class collisionKernel
{
protected:

    // Protected data

        //- Dictionary
        const dictionary& dict_;

        //- Mesh
        const fvMesh& mesh_;

        //- Quadrature approximation
        const velocityQuadratureApproximation& quadrature_;

        //- Moment indicies ues to map moments
        const labelListList& momentOrders_;

        //- Nodes indexes
        const labelListList& nodeIndexes_;

        //- Velocity indexes
        const labelList& velocityIndexes_;

        //- Number of dimensions
        const label nDimensions_;

        //- List of velocity moment orders
        labelListList velocityMomentOrders_;

        //- List of velocity node indexes
        labelListList velocityNodeIndexes_;

        //- Size index
        label sizeIndex_;

        //- Number of sizes
        label nSizes_;

        //- Refrence to particle diameter
        tmp<volScalarField> dp_;

        //- List of patricle densities
        scalarList rhos_;

        //- Minimum diameter
        scalar minD_;

        //- Volume fraction of a node, or of a size, below which it is
        //  taken as carrying no particles that collide
        scalar minM0_;

        //- Is an implicit solution used
        Switch implicit_;


    // Protected functions

        static tmp<volScalarField> lookupOrInitialize
        (
            const fvMesh& mesh,
            const word& name,
            const dictionary& dict,
            const word& entryName,
            const dimensionSet& dims
        );

        //- Return the diameter given a node and cell
        scalar d(const label node, const label celli) const;

public:

    // Static Data Members

        //- Freezing point of the radial distribution of Torquato
        static const scalar alphaFreezing;

        //- Random close packing, at which it diverges
        static const scalar alphaPacking;


    // Static Member Functions

        //- Radial distribution at contact of a monodisperse system, of
        //  Torquato
        static scalar g0(const scalar alpha);

        //- Its derivative with respect to the volume fraction
        static scalar dg0dAlpha(const scalar alpha);

        //- Radial distribution at contact of a pair of sizes, of Santos et
        //  al., given the Sauter mean diameter of the particles
        static scalar g0Pair
        (
            const scalar alpha,
            const scalar d32,
            const scalar di,
            const scalar dj
        );


    //- Runtime type information
    TypeName("collisionKernel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        collisionKernel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const velocityQuadratureApproximation& quadrature
        ),
        (dict, mesh, quadrature)
    );


    // Constructors

        //- Construct from components
        collisionKernel
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const velocityQuadratureApproximation& quadrature
        );

        //- Disallow default bitwise copy construct
        collisionKernel(const collisionKernel&) = delete;


    // Selectors

        static autoPtr<collisionKernel> New
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const velocityQuadratureApproximation& quadrature
        );


    //- Destructor
    virtual ~collisionKernel();


    // Member Functions

        //- Whether the kernel is implicit, its moments relaxed in relax and
        //  not integrated with the explicit sources
        virtual bool implicit() const
        {
            return implicit_;
        }

        //- Update collision sources in a cell
        virtual void updateCells(const label celli) = 0;

        //- Relax the moments over a step towards the equilibrium of the
        //  kernel, where the kernel is implicit: the moments, those of the
        //  quadrature of the kernel, are as the transport has left them,
        //  and those the collisions conserve are not changed
        virtual void relax
        (
            volVelocityMomentFieldSet& moments,
            const scalar deltaT
        )
        {}

        //- Whether the kernel has terms of the spatial operator, a
        //  collisional flux and a source in the gradients of the moments,
        //  which enter the transport equations of the moments
        virtual bool spatialTerms() const
        {
            return false;
        }

        //- Update the terms of the spatial operator on the nodes the
        //  advection has put on the faces
        virtual void updateSpatialTerms(const velocityMomentAdvection&)
        {}

        //- Courant number of the terms of the kernel in the spatial
        //  operator, added to that of the free transport
        virtual scalar CoNum() const
        {
            return 0;
        }

        //- Return explicit collision source term
        virtual scalar explicitCollisionSource
        (
            const labelList& momentOrder,
            const label celli
        ) const = 0;

        //- Return implicit collision source matrix
        virtual tmp<fvScalarMatrix> implicitCollisionSource
        (
            const volVelocityMoment& m
        ) const = 0;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const collisionKernel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
