/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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
    Foam::populationBalanceSubModels::impurityIncorporationModel

Description
    Abstract base class of the laws of the effect of an impurity on a growing
    crystal and of its incorporation in it. A law gives

    - the growth factor f, by which the impurity reduces the rate of growth
      the crystal has in the pure solution, G = f G_0;
    - the deposit ratio r, the mass of impurity over that of the crystal in
      the layer that deposits.

    The mother liquor a crystal occludes as it grows adds to the deposit
    ratio of any law,

    \f[
        r = r_\mathrm{law} + \epsilon_\mathrm{occ} \frac{C_i}{\rho_c},
    \f]

    with \f$\epsilon_\mathrm{occ}\f$ the volume of liquor per volume of
    crystal, C_i the concentration of the impurity and \f$\rho_c\f$ the
    density of the crystal,

    \verbatim
        inclusion
        {
            epsOcc      1e-4;
        }
    \endverbatim

    The laws read the concentrations, the temperature and the supersaturation
    of the stage of the integration they are evaluated at.

SourceFiles
    impurityIncorporationModel.C

\*---------------------------------------------------------------------------*/

#ifndef impurityIncorporationModel_H
#define impurityIncorporationModel_H

#include "dictionary.H"
#include "volFields.H"
#include "dimensionedTypes.H"
#include "runTimeSelectionTables.H"
#include "soluteExchange.H"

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

        //- Mesh
        const fvMesh& mesh_;

        //- Concentration of the solute
        const volScalarField& solute_;

        //- Concentration of the impurity
        const volScalarField& impurity_;

        //- Temperature
        const volScalarField& T_;

        //- Relative supersaturation
        const volScalarField& sigma_;

        //- Density of the crystals
        const scalar rhoCrystal_;

        //- Volume of the liquor occluded per volume of crystal
        const scalar epsOcc_;


    // Protected Member Functions

        //- Concentration of the solute in a cell, without the round-off below
        //  zero
        scalar soluteConcentration(const label celli) const
        {
            return max(solute_[celli], scalar(0));
        }

        //- Concentration of the impurity in a cell, without the round-off
        //  below zero
        scalar impurityConcentration(const label celli) const
        {
            return max(impurity_[celli], scalar(0));
        }

        //- Temperature in a cell
        scalar temperature(const label celli) const
        {
            return T_[celli];
        }

        //- Langmuir coverage K c/(1 + K c)
        static scalar langmuir(const scalar K, const scalar c)
        {
            return K*c/(1 + K*c);
        }

        //- Read a scalar that cannot be negative
        static scalar readNonNegative(const dictionary& dict, const word& key);

        //- Read a scalar that has to be positive
        static scalar readPositive(const dictionary& dict, const word& key);

        //- Read a coefficient of the given dimensions: positive if
        //  strictlyPositive, not negative otherwise, of any sign if signFree
        static scalar readDimensioned
        (
            const dictionary& dict,
            const word& key,
            const dimensionSet& dims,
            const bool strictlyPositive = false,
            const bool signFree = false
        );

        //- Fraction of the surface the impurity covers; zero by default
        virtual scalar calcCoverage(const label celli) const;

        //- Growth factor for the given coverage; one by default
        virtual scalar calcGrowthFactor
        (
            const label celli,
            const scalar coverage
        ) const;

        //- Deposit ratio of the law, without the liquor occluded, at the rate
        //  of growth given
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
            const soluteExchange& solute,
            const volScalarField& impurity
        ),
        (dict, mesh, solute, impurity)
    );


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        impurityIncorporationModel
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );

        //- Disallow default bitwise copy construct
        impurityIncorporationModel(const impurityIncorporationModel&) = delete;


    // Selectors

        //- The law the entry impurityIncorporationModel names
        static autoPtr<impurityIncorporationModel> New
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~impurityIncorporationModel() = default;


    // Member Functions

        //- Advance what the law integrates itself, once per time step before
        //  the sources are computed; nothing by default
        virtual void preUpdate()
        {}

        //- Fraction of the surface of the crystals of a cell the impurity
        //  covers [-]
        scalar coverage(const label celli) const
        {
            return calcCoverage(celli);
        }

        //- Growth factor f in a cell [-]
        scalar growthFactor(const label celli) const
        {
            return calcGrowthFactor(celli, calcCoverage(celli));
        }

        //- Deposit ratio r in a cell for crystals that grow at the rate given,
        //  the impurity taken into account [-]
        scalar depositRatio(const label celli, const scalar growthRate) const;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const impurityIncorporationModel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
