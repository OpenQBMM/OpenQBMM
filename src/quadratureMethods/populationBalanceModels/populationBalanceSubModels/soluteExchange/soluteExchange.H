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
    Foam::populationBalanceSubModels::soluteExchange

Description
    Exchange of mass between crystals and the solute they grow from.

    The size of a crystal is a length L and its volume k_v L^3, so that the
    crystals hold the mass rho_c k_v m_3 per unit volume, m_3 being the third
    moment of the length. Growth and nucleation change the crystals and the
    solute of a cell only by what one gives to the other, and aggregation and
    breakup do not change m_3. The mass of the two together,

    \f[
        M = C + \rho_c k_v m_3,
    \f]

    is therefore constant while the sources are integrated, and gives the
    concentration of the solute at every stage of the integration,

    \f[
        C = M - \rho_c k_v m_3,
    \f]

    with no equation of its own. The sources read the relative
    supersaturation

    \f[
        \sigma = \frac{C - C_\mathrm{sat}(T)}{C_\mathrm{sat}(T)}
    \f]

    of the stage they are evaluated at: with the adaptive integration of the
    sources growth ends at saturation whatever the step, and its tolerances
    hold for the solute as for the crystals. With the explicit Euler scheme
    (solveOde off) the sources are those of the start of the step, which has
    to be short against the growth. The temperature, and with it C_sat, is
    that of the start of the step. The basis of sigma is that of the
    solubility (solutionSaturationModel).

    M is taken from the moments as transported, before they are inverted, so
    that any change of m_3 by the inversion returns to the solute.

    The concentration is per unit volume of the suspension, the solubility
    per unit volume of the solution: the crystals are assumed to take a
    negligible part of the volume. The heat of crystallization is neglected.

    \table
        Property         | Description                      | Required | Default
        rhoCrystal       | Density rho_c of the crystals    | yes      |
        shapeFactor      | Volume k_v of a crystal of unit length | no | pi/6
        solute           | Name of the concentration C      | no       | C
        temperature      | Name of the temperature          | no       | T
        supersaturation  | Name of sigma                    | no       | sigma
        saturationModel  | Dictionary of the solubility     | yes      |
    \endtable

    The concentration and the temperature are the fields of the solver, which
    must transport them, from their values at the start of the time step,
    before every solution of the population balance. Those the solver does not
    have are read from the time directory: the temperature then stays the
    same, and only the crystals change the concentration.

SourceFiles
    soluteExchange.C

\*---------------------------------------------------------------------------*/

#ifndef soluteExchange_H
#define soluteExchange_H

#include "volFields.H"
#include "solutionSaturationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

/*---------------------------------------------------------------------------*\
                       Class soluteExchange Declaration
\*---------------------------------------------------------------------------*/

class soluteExchange
{
    // Private data

        //- Mesh
        const fvMesh& mesh_;

        //- Solubility
        autoPtr<solutionSaturationModel> saturationModel_;

        //- Density of the crystals
        const scalar rhoCrystal_;

        //- Volume of a crystal of unit length
        const scalar shapeFactor_;

        //- Mass of the crystals per unit volume over their third moment
        const scalar crystalMass_;

        //- Concentration of the solute, where the solver has none
        autoPtr<volScalarField> ownC_;

        //- Concentration of the solute
        volScalarField& C_;

        //- Temperature, where the solver has none
        autoPtr<volScalarField> ownT_;

        //- Temperature
        const volScalarField& T_;

        //- Concentration at saturation
        volScalarField Csat_;

        //- Relative supersaturation
        volScalarField sigma_;

        //- Mass of the solute and the crystals per unit volume
        scalarField mass_;

        //- Concentration at the start of the step
        scalarField C0_;


    // Private Member Functions

        //- Update the solubility
        void updateSaturation();

        //- Update the supersaturation everywhere
        void updateSupersaturation();


public:

    // Constructors

        //- Construct from the dictionary soluteExchange and the mesh
        soluteExchange(const dictionary& dict, const fvMesh& mesh);

        //- Disallow default bitwise copy construct
        soluteExchange(const soluteExchange&) = delete;


    //- Destructor
    ~soluteExchange() = default;


    // Member Functions

        //- The field read from the time directory, or null where the solver
        //  has registered it
        static autoPtr<volScalarField> readField
        (
            const word& name,
            const fvMesh& mesh
        );

        //- Set a concentration read from the time directory back to its
        //  value at the start of the time step, which every solution of the
        //  population balance in the step starts from
        static void restart(const autoPtr<volScalarField>& ownC);

        //- Stop where the exchange took the concentration C of a cell below
        //  zero, or further below it, from C0 by more than the inversion of
        //  the moments moves the mass the crystals hold
        static void checkConcentration
        (
            const volScalarField& C,
            const label celli,
            const scalar C0,
            const scalar crystalMass
        );

        //- Concentration of the solute [kg/m^3]
        const volScalarField& C() const
        {
            return C_;
        }

        //- Temperature [K]
        const volScalarField& T() const
        {
            return T_;
        }

        //- Relative supersaturation [-]
        const volScalarField& sigma() const
        {
            return sigma_;
        }

        //- Density of the crystals [kg/m^3]
        scalar rhoCrystal() const
        {
            return rhoCrystal_;
        }

        //- Volume of a crystal of unit length [-]
        scalar shapeFactor() const
        {
            return shapeFactor_;
        }

        //- Mass of the crystals per unit volume over their third moment
        scalar crystalMass() const
        {
            return crystalMass_;
        }

        //- Start a step from the third moment m3 as transported, before the
        //  moments are inverted
        void start(const volScalarField& m3);

        //- Set the solute of a cell to that of the third moment m3
        inline void update(const label celli, const scalar m3);

        //- End the step at the third moment m3
        void finish(const volScalarField& m3);


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const soluteExchange&) = delete;
};


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

inline void soluteExchange::update(const label celli, const scalar m3)
{
    C_[celli] = mass_[celli] - crystalMass_*m3;
    sigma_[celli] =
        saturationModel_->supersaturation(C_[celli], Csat_[celli]);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
