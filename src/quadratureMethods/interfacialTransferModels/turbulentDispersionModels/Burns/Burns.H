/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::turbulentDispersionModels::Burns

Description
    Turbulent dispersion of Burns et al. (2004), the Favre average of the
    drag: the turbulence of the phase around a node drives it down the
    gradient of the volume fraction of its phase, with the coefficient

    \f[
        D = C_{TD} K_{drag} \frac{\nu_t}{Sc_t}
            \left(\frac{1}{\alpha_d} + \frac{1}{\alpha_c}\right)
    \f]

    of the force \f$-D \nabla \alpha_d\f$ on the node, with \f$K_{drag}\f$
    the drag coefficient per unit volume of the drag model of the same
    pair, \f$\nu_t\f$ the turbulent viscosity of the phase around the node,
    \f$Sc_t\f$ the turbulent Schmidt number and \f$\alpha_d\f$,
    \f$\alpha_c\f$ the volume fractions of the whole dispersed and
    continuous phases, both at least residualAlpha. The state of the phase
    around the node must carry its turbulent viscosity
    (phaseState::setTurbulentViscosity).

    Reference
    \verbatim
        "The Favre averaged drag model for turbulent dispersion in Eulerian
        multi-phase flows"
        A D Burns, T Frank, I Hamill, J-M Shi
        5th International Conference on Multiphase Flow, Yokohama
        Paper 392, 2004
    \endverbatim

Usage
    \verbatim
    turbulentDispersion
    (
        (air in water)
        {
            type            Burns;
            Ctd             1;
            Sct             0.9;
            residualAlpha   0.01;
        }
    );
    \endverbatim

    \table
        Property      | Description                        | Required | Default
        Ctd           | Coefficient C_TD                   | no       | 1
        Sct           | Turbulent Schmidt number           | no       | 0.9
        residualAlpha | Floor of the phase fractions       | no       | 0.01
    \endtable

SourceFiles
    Burns.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferBurns_H
#define interfacialTransferBurns_H

#include "turbulentDispersionModel.H"
#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace turbulentDispersionModels
{

/*---------------------------------------------------------------------------*\
                            Class Burns Declaration
\*---------------------------------------------------------------------------*/

class Burns
:
    public turbulentDispersionModel
{
    // Private data

        //- The coefficient of the dispersion
        const dimensionedScalar Ctd_;

        //- The turbulent Schmidt number of the phase around the node
        const dimensionedScalar Sct_;

        //- The floor of the volume fractions of the two phases
        const dimensionedScalar residualAlpha_;

        //- The drag of the pair
        autoPtr<dragModel> drag_;


public:

    //- Runtime type information
    TypeName("Burns");


    // Constructors

        //- Construct from a dictionary and the pair
        Burns(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~Burns();


    // Member Functions

        //- The coefficient on the gradient of the volume fraction of the
        //  phase of the node
        virtual tmp<volScalarField> K(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace turbulentDispersionModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
