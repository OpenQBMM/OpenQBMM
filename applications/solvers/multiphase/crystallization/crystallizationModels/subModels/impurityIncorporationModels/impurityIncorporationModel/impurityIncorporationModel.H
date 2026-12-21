/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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
    Foam::populationBalanceSubModels::impurityIncorporationModel

Description
    Base class for impurity incorporation models used with the normalized
    impurity coordinate x = r/rMax, where r is the impurity-to-host mass
    ratio of a crystal.

    A model supplies the two quantities the population balance needs:

      - growthFactor: f_inh in G_L = G_0 f_inh, the growth inhibition by the
        impurity;
      - depositRatio: r_inc, the impurity-to-host mass ratio of newly
        deposited material, which sets dx/dt = (3 G_L/L)(r_inc/rMax - x).

    Mother-liquor inclusion can be added to any model through

    \verbatim
        inclusion
        {
            epsOcc      1e-4;   // occluded liquor volume per host volume
        }
    \endverbatim

    which adds epsOcc*Ci/rhoHost to the deposit ratio.

    These models are separate from impurityAdsorptionModel, which serves the
    (L, z) population balance.

SourceFiles
    impurityIncorporationModel.C

\*---------------------------------------------------------------------------*/

#ifndef impurityIncorporationModel_H
#define impurityIncorporationModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
               Class impurityIncorporationModel Declaration
\*---------------------------------------------------------------------------*/

class impurityIncorporationModel
{
protected:

    // Protected data

        //- Model coefficients
        const dictionary& dict_;

        //- Computational mesh
        const fvMesh& mesh_;

        //- Host crystal density [kg/m3]
        const scalar rhoHost_;

        //- Volume shape factor of the host-equivalent crystal
        const scalar volumeShapeFactor_;

        //- Dissolved solute concentration
        const volScalarField& solute_;

        //- Dissolved impurity concentration
        const volScalarField& impurity_;

        //- Temperature
        const volScalarField& T_;

        //- Relative supersaturation
        const volScalarField& sigma_;

        //- Occluded liquor volume per deposited host volume
        scalar epsOcc_;

        //- Surface coverage by the impurity
        volScalarField coverage_;

        //- Growth inhibition factor
        volScalarField growthFactor_;


    // Protected Member Functions

        //- Non-negative solute concentration in a cell, checked for validity
        scalar soluteConcentration(const label celli) const;

        //- Non-negative impurity concentration in a cell, checked
        scalar impurityConcentration(const label celli) const;

        //- Langmuir coverage K c/(1 + K c)
        static scalar langmuir(const scalar K, const scalar c);

        //- Read a finite, non-negative scalar
        static scalar readNonNegative(const dictionary& dict, const word& key);

        //- Read a finite, strictly positive scalar
        static scalar readPositive(const dictionary& dict, const word& key);

        //- Read a finite dimensioned coefficient and return its value.
        //  The value must be positive if strictlyPositive is true and
        //  non-negative otherwise; signFree skips the sign check.
        static scalar readDimensioned
        (
            const dictionary& dict,
            const word& key,
            const dimensionSet& dims,
            const bool strictlyPositive = false,
            const bool signFree = false
        );

        //- Temperature in a cell, checked to be positive
        scalar temperature(const label celli) const;

        //- Surface coverage in a cell
        virtual scalar calcCoverage(const label celli) const;

        //- Growth inhibition factor in a cell for a given coverage
        virtual scalar calcGrowthFactor
        (
            const label celli,
            const scalar coverage
        ) const;

        //- Deposit ratio without inclusion
        virtual scalar latticeDepositRatio
        (
            const label celli,
            const scalar growthRate
        ) const = 0;


public:

    //- Runtime type information
    TypeName("impurityIncorporationModel");

    // Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        impurityIncorporationModel,
        dictionary,
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const scalar rhoHost,
            const scalar volumeShapeFactor
        ),
        (dict, mesh, rhoHost, volumeShapeFactor)
    );


    // Constructors

        //- Construct from a coefficient dictionary, mesh and host properties
        impurityIncorporationModel
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const scalar rhoHost,
            const scalar volumeShapeFactor
        );

        //- Disallow copy construction
        impurityIncorporationModel(const impurityIncorporationModel&) = delete;


    // Selectors

        //- Select the model named by the entry impurityIncorporationModel
        static autoPtr<impurityIncorporationModel> New
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const scalar rhoHost,
            const scalar volumeShapeFactor
        );


    //- Destructor
    virtual ~impurityIncorporationModel() = default;


    // Member Functions

        //- Update model state before population-balance source evaluation
        virtual void preUpdate();

        //- Recalculate the coverage and growth factor fields
        virtual void correct();

        //- Surface coverage in a cell
        scalar coverage(const label celli) const
        {
            return coverage_[celli];
        }

        //- Growth inhibition factor f_inh in a cell
        scalar growthFactor(const label celli) const
        {
            return growthFactor_[celli];
        }

        //- Impurity-to-host mass ratio of newly deposited material for a
        //  crystal growing at growthRate (inhibition included)
        scalar depositRatio(const label celli, const scalar growthRate) const;

        //- Upper bound of the deposit ratio used to normalize x
        virtual scalar rMax() const = 0;

        //- Normalized deposit composition r_inc/rMax
        scalar thetaE(const label celli, const scalar growthRate) const
        {
            return depositRatio(celli, growthRate)/rMax();
        }

        //- Dissolved solute concentration field
        const volScalarField& solute() const
        {
            return solute_;
        }

        //- Dissolved impurity concentration field
        const volScalarField& impurity() const
        {
            return impurity_;
        }


    // Member Operators

        //- Disallow assignment
        void operator=(const impurityIncorporationModel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
