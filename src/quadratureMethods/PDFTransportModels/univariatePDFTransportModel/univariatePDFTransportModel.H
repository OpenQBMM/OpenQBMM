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
    Foam::PDFTransportModels::univariatePDFTransportModel

Description
    Solve a univariate PDF transport equation with the quadrature method of
    moments.

SourceFiles
    univariatePDFTransportModel.C

\*---------------------------------------------------------------------------*/

#ifndef univariatePDFTransportModel_H
#define univariatePDFTransportModel_H

#include "PDFTransportModel.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "univariateMomentAdvection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{

/*---------------------------------------------------------------------------*\
                Class univariatePDFTransportModel Declaration
\*---------------------------------------------------------------------------*/

class univariatePDFTransportModel
:
    public PDFTransportModel
{
protected:

    // Protected data

        //- Univariate quadrature approximation of the distribution
        scalarQuadratureApproximation quadrature_;

        //- Moment advection
        autoPtr<univariateMomentAdvection> momentAdvection_;

        //- Whether the advection is integrated in time with the strong
        //  stability preserving Runge-Kutta scheme of second order, rather
        //  than with the explicit Euler step
        bool SSPRK2_;

    // Protected member functions


        //- Calculate implicit source terms
        virtual tmp<fvScalarMatrix> implicitMomentSource
        (
            const volScalarMoment& moment
        ) = 0;

        //- Read the moments as transported, before they are inverted and
        //  their sources are integrated; nothing by default
        virtual void startMomentSources()
        {}

        //- Calculate explicit source terms with realizable ODE solver
        virtual void explicitMomentSource() = 0;

        //- Are moments updated due to sources
        virtual bool solveMomentSources() const = 0;

        //- Whether the realizable ODE solver integrates the sources
        virtual bool solveMomentOde() const = 0;

        //- Advance the moments by the advection over the step with the
        //  second-order strong stability preserving Runge-Kutta scheme,
        //  then by the implicit source from the advected moments
        void solveSSPRK2();


public:

    // Constructors

        //- Construct from components, the supports those of the coordinates of
        //  the distribution, the size or the scalar first
        univariatePDFTransportModel
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh,
            const surfaceScalarField& phi,
            const List<supportType>& supports
        );


    //- Destructor
    virtual ~univariatePDFTransportModel();


    // Member Functions

        //- Access

            //- Returns a const reference to the quadrature approximation
            inline const scalarQuadratureApproximation& quadrature() const;

            //- Return the maximum Courant number ensuring moment realizability
            inline scalar realizableCo() const;

        //-Edit

            //- Transport the moments over the step, without their sources
            //  and without inverting them
            void transport();

            //- Solve univariate PDF transport equation
            virtual void solve();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace PDFTransportModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "univariatePDFTransportModelI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
