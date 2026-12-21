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
    Foam::populationBalanceSubModels::crystalImpurity

Description
    An impurity of the solution crystals grow from, and its exchange with
    them.

    A crystal carries the ratio r of the mass of impurity it holds to its own
    as a coordinate of the population, so that the crystals hold the mass
    \f$\rho_c k_v m_{31}\f$ of the impurity per unit volume, with
    \f$m_{31} = \langle L^3 r \rangle\f$, \f$\rho_c\f$ their density and k_v
    their shape factor. As the solute (soluteExchange), the impurity of a
    cell, dissolved and in the crystals,

    \f[
        M_i = C_i + \rho_c k_v m_{31},
    \f]

    is constant while the sources are integrated, and gives the
    concentration C_i in the solution at every stage. M_i is taken from the
    moments as transported, before they are inverted.

    The layer that deposits on a crystal has the ratio r_d of the law of
    incorporation (impurityIncorporationModel), so that the ratio of a
    crystal of length L that grows at the rate G follows

    \f[
        \frac{d r}{d t} = \frac{3 G}{L} (r_d - r).
    \f]

    A crystal that dissolves returns its impurity in proportion to the mass
    it loses, its composition being taken as uniform, and keeps its ratio.

    \table
        Property     | Description                          | Required | Default
        field        | Name of the concentration C_i        | yes      |
        nucleusRatio | Ratio r of a nucleus                 | no       | 0
        impurityIncorporationModel | Law of incorporation   | yes      |
    \endtable

    The entries of the law are in the same dictionary. The concentration is
    the field the solver transports, or is read from the time directory where
    it has none, as that of the solute (soluteExchange). The ratio of the mass
    of impurity to that of the crystals is written as the field
    impurityRatio.\<name\>.

SourceFiles
    crystalImpurity.C

\*---------------------------------------------------------------------------*/

#ifndef crystalImpurity_H
#define crystalImpurity_H

#include "soluteExchange.H"
#include "impurityIncorporationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                       Class crystalImpurity Declaration
\*---------------------------------------------------------------------------*/

class crystalImpurity
{
    // Private data

        //- Solute of the crystals
        const soluteExchange& solute_;

        //- Concentration of the impurity, where the solver has none
        autoPtr<volScalarField> ownC_;

        //- Concentration of the impurity
        volScalarField& C_;

        //- Ratio of the mass of impurity to that of the crystal in a nucleus
        const scalar nucleusRatio_;

        //- Law of incorporation
        autoPtr<impurityIncorporationModel> incorporation_;

        //- Mass of the impurity, dissolved and in the crystals, per unit
        //  volume
        scalarField mass_;

        //- Concentration at the start of the step
        scalarField C0_;

        //- Mass of impurity over that of the crystals
        volScalarField ratio_;


public:

    // Constructors

        //- Construct from the name and the dictionary of the impurity, the
        //  mesh and the solute
        crystalImpurity
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute
        );

        //- Disallow default bitwise copy construct
        crystalImpurity(const crystalImpurity&) = delete;


    //- Destructor
    ~crystalImpurity() = default;


    // Member Functions

        //- Law of incorporation
        const impurityIncorporationModel& incorporation() const
        {
            return incorporation_();
        }

        //- Ratio of a nucleus
        scalar nucleusRatio() const
        {
            return nucleusRatio_;
        }

        //- Start a step from the moment m31 as transported, before the moments
        //  are inverted
        void start(const volScalarField& m31);

        //- Set the concentration of a cell to that of the moment m31
        inline void update(const label celli, const scalar m31)
        {
            C_[celli] = mass_[celli] - solute_.crystalMass()*m31;
        }

        //- Set the ratio written to that of the moment m31 and the third
        //  moment m3 of the length
        void updateRatio(const volScalarField& m31, const volScalarField& m3);

        //- End the step at the moment m31 and the third moment m3 of the
        //  length
        void finish(const volScalarField& m31, const volScalarField& m3);


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const crystalImpurity&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
