/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::interfacialTransfer::pseudoTurbulenceModel

Description
    Base class of the pseudo-turbulence of the phase around a dispersed
    node: the velocity fluctuations made by the wakes and the displacement
    of the bubbles, present in a laminar flow too. For an ordered pair, a
    model gives three quantities of the continuous phase, each carried by
    the share of the node among the nodes of its phase, so that a solver
    sums them over the nodes:

    - k, the pseudo-turbulent kinetic energy per unit mass;
    - K, the pseudo-turbulent Reynolds stress \f$<u' u'>\f$ per unit mass;
    - alphaPT, the pseudo-turbulent diffusivity tensor of a scalar of given
      molecular diffusivity.

    The stress and the diffusivity are axisymmetric about the slip
    \f$W = U_d - U_c\f$:

    \f[
        T = T_\perp I + (T_\parallel - T_\perp) w w,
        \qquad
        w = \frac{W}{|W|}
    \f]

    and vanish where the slip vanishes. A model that transports the
    pseudo-turbulent energy implements correct().

See also
    Foam::interfacialTransfer::pseudoTurbulenceModels::Subramaniam

SourceFiles
    pseudoTurbulenceModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferPseudoTurbulenceModel_H
#define interfacialTransferPseudoTurbulenceModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                   Class pseudoTurbulenceModel Declaration
\*---------------------------------------------------------------------------*/

class pseudoTurbulenceModel
{
public:

    //- The stress is a symmetric tensor field
    typedef volSymmTensorField fieldType;

    //- Runtime type information
    TypeName("pseudoTurbulenceModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            pseudoTurbulenceModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of the stress, per unit mass
        static const dimensionSet dimK;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        pseudoTurbulenceModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~pseudoTurbulenceModel();


    // Selectors

        //- Select from the dictionary of the model and its pair
        static autoPtr<pseudoTurbulenceModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- The pseudo-turbulent kinetic energy per unit mass of the phase
        //  around the node, carried by the share of the node
        virtual tmp<volScalarField> k(const orderedPair& pair) const = 0;

        //- The pseudo-turbulent Reynolds stress per unit mass of the phase
        //  around the node, carried by the share of the node
        virtual tmp<volSymmTensorField> K(const orderedPair& pair) const = 0;

        //- The pseudo-turbulent diffusivity of a scalar of given molecular
        //  diffusivity in the phase around the node, carried by the share
        //  of the node
        virtual tmp<volSymmTensorField> alphaPT
        (
            const orderedPair& pair,
            const volScalarField& alphaMolecular
        ) const = 0;

        //- Advance the transported quantities of the model over a step;
        //  empty for an algebraic model
        virtual void correct()
        {}

        //- The tensor axisymmetric about a direction, with the component
        //  given along it and the one across it
        static tmp<volSymmTensorField> axisymmetric
        (
            const volScalarField& parallel,
            const volScalarField& perpendicular,
            const volVectorField& direction
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
