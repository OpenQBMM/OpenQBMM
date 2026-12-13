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
    Foam::PDFTransportModels::velocityPDFTransportModel

Description
    Solve the transport equation of the moments of a velocity distribution,
    or of a joint distribution of velocity and other coordinates: the
    advection of the moments by a velocity moment advection scheme, and
    their sources, implicit ones in the moment equations and explicit ones
    integrated by the model after the transport.

    solve does the two in sequence. A solver that couples the transport to
    its pressure uses them apart: it sets the flux of every node on the
    advection scheme (momentAdvection), advects the moments from the start
    of the step on those fluxes with advect, as many times as it corrects
    them, and integrates the sources once with integrateSources.

SourceFiles
    velocityPDFTransportModel.C

\*---------------------------------------------------------------------------*/

#ifndef velocityPDFTransportModel_H
#define velocityPDFTransportModel_H

#include "PDFTransportModel.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "velocityMomentAdvection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{

/*---------------------------------------------------------------------------*\
                Class velocityPDFTransportModel Declaration
\*---------------------------------------------------------------------------*/

class velocityPDFTransportModel
:
    public PDFTransportModel
{
protected:

    // Protected data

        //- Velocity quadrature approximation of the distribution
        velocityQuadratureApproximation quadrature_;

        //- Moment advection
        autoPtr<velocityMomentAdvection> momentAdvection_;

        //- Name of the density of the fluid, read where the advection is
        //  that of a mass-weighted distribution
        const word rhoName_;

    // Protected member functions

        //- Whether the distribution is mass-weighted, its advection carried
        //  by a mass flux: the moments obey d(rho m)/dt + div(rho U m) =
        //  sources, and the implicit source of a moment is that of rho m
        bool densityWeighted() const;

        //- The density of the fluid, of a mass-weighted distribution
        const volScalarField& rho() const;


        //- Update implicit collision source terms
        virtual void updateImplicitMomentSource() = 0;

        //- Relax the transported moments over the step towards the
        //  equilibrium of a source that is implicit in the moments
        virtual void relaxMoments()
        {}

        //- Calculate implicit source terms
        virtual tmp<fvScalarMatrix> implicitMomentSource
        (
            const volVelocityMoment& moment
        ) = 0;

        //- Calculate explicit source terms with realizable ODE solver
        virtual void explicitMomentSource() = 0;

        //- Are moments updated due to sources
        virtual bool solveMomentSources() const = 0;

        //- Whether the realizable ODE solver integrates the sources
        virtual bool solveMomentOde() const = 0;

        //- Solve the moment equations on the advection terms the scheme
        //  holds, from the moments at the start of the step, relax the
        //  moments towards the equilibrium of an implicit source, and
        //  update the quadrature
        void solveMomentEquations();


public:

    // Constructors

        //- Construct from components
        velocityPDFTransportModel
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh,
            const List<supportType>& supports
        );


    //- Destructor
    virtual ~velocityPDFTransportModel();


    // Member Functions

        //- Access

            //- Returns a const reference to the quadrature approximation
            virtual inline const velocityQuadratureApproximation& quadrature() const;

            //- Return the maximum Courant number ensuring moment realizability
            virtual inline scalar realizableCo() const;

            //- The factor on the present step up to which the transport of
            //  the moments is realizable, the scheme's
            virtual inline scalar realizableDeltaTFactor() const;

            //- Return the maximum Courant number based on velocities
            virtual inline scalar CoNum() const;

            //- The advection scheme of the moments
            const velocityMomentAdvection& momentAdvection() const
            {
                return momentAdvection_();
            }

            //- Non-const access to the advection scheme, whose node fluxes
            //  a solver sets
            velocityMomentAdvection& momentAdvection()
            {
                return momentAdvection_();
            }


        //-Edit

            //- Solve velocity PDF transport equation: advect the moments
            //  with the velocities of the nodes, then integrate the sources
            virtual void solve();

            //- Advect the moments from the start of the step on the fluxes
            //  of the nodes set on the advection scheme
            virtual void advect();

            //- Integrate the explicit sources of the moments
            virtual void integrateSources();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace PDFTransportModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "velocityPDFTransportModelI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
