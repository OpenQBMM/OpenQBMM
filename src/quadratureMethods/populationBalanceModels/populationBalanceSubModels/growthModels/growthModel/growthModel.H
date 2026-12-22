/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015 by Matteo Icardi
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2020-2026 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::growthModel

Description
    Abstract class of the growth models, and the source of the moments they
    give.

    A model gives the rate of change of the diameter of a particle, dd/dt
    [m/s], at the diameter d of the sphere of the size abscissa x of a node
    (Kg). The rate of the abscissa is dx/dt = (dx/dd) dd/dt: dd/dt on a
    length, (pi d^2/2) dd/dt on a volume and rho (pi d^2/2) dd/dt on a mass
    (quadratureNode). A law written on the volume of a particle gives
    dd/dt = 2 (dv/dt)/(pi d^2) in closed form. The source of the moment of
    order k in the size is the rate of change of the share
    c x^(k + q) of the particles in it (quadratureNode),

    \f[
        S = \sum_i \frac{w_i}{x_i^q} (k + q) x_i^{k + q - 1}
            \frac{d x_i}{d t},
    \f]

    w/x^q being n c, the number density times the coefficient of the
    share; it is summed over the nodes whose diameter lies between
    minAbscissa and maxAbscissa, 0 and GREAT by default.

SourceFiles
    growthModel.C

\*---------------------------------------------------------------------------*/

#ifndef growthModel_H
#define growthModel_H

#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"
#include "quadratureApproximations.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                    Class growthModel Declaration
\*---------------------------------------------------------------------------*/

class growthModel
{
protected:

    // Protected data

        //- Dictionary of the model
        const dictionary& dict_;

        //- Mesh
        const fvMesh& mesh_;

        //- Coefficient of the growth rate
        const dimensionedScalar Cg_;

        //- Smallest size the model applies to
        scalar minAbscissa_;

        //- Largest size the model applies to
        scalar maxAbscissa_;


public:

    //- Runtime type information
    TypeName("growthModel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        growthModel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh
        ),
        (dict, mesh)
    );


    // Constructors

        //- Construct from the dictionary of the model, with the coefficient
        //  CgDefault where the dictionary gives none
        growthModel
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const dimensionedScalar& CgDefault
        );

        //- Disallow default bitwise copy construct
        growthModel(const growthModel&) = delete;


    // Selectors

        static autoPtr<growthModel> New
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~growthModel();


    // Member Functions

        //- Rate of change of the diameter of a particle of diameter d in
        //  a cell, dd/dt [m/s]
        virtual scalar Kg
        (
            const scalar& d,
            const label celli,
            const label environment = 0
        ) const = 0;

        //- Smallest diameter that grows or shrinks [m]
        scalar minAbscissa() const
        {
            return minAbscissa_;
        }

        //- Rate of growth of the diameter within the bounds of the model, on
        //  the diameter, and zero outside
        inline scalar rate(const scalar d, const label celli) const
        {
            return
                d >= minAbscissa_ && d < maxAbscissa_
              ? Kg(d, celli)
              : scalar(0);
        }

        //- Growth source of a moment of a scalar quadrature
        virtual scalar phaseSpaceConvection
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature
        );

        //- Growth source of a moment of a quadrature with velocities
        virtual scalar phaseSpaceConvection
        (
            const labelList& momentOrder,
            const label celli,
            const velocityQuadratureApproximation& quadrature
        );


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const growthModel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
