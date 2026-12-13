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
    Foam::interfacialTransfer::fluidMediatedStressModels::Panicker

Description
    Fluid-mediated stress of Panicker et al. (2018): the disturbance a
    bubble makes in the liquid changes the drag on its neighbours, and the
    stress pushes the bubbles down the gradient of their volume fraction.
    The stress of node i is \f$K_i G(\alpha)\f$, with

    \f[
        K_i = 0.75\, C_{d,i} C_{dis} \rho_c |U_{r,i}|^2,
        \qquad
        G(\alpha) = \frac{\alpha^2}{2} - a \frac{\alpha^3}{3}
            + b \frac{\alpha^4}{4}
    \f]

    where b = 1/2, a = 7/6, \f$\alpha\f$ is the volume fraction of all the
    bubbles, \f$U_{r,i}\f$ the slip of the node and \f$C_{d,i}\f$ the drag
    coefficient of the drag model of the same pair, without its swarm
    correction. With one node, \f$G'(\alpha) K\f$ is the dispersion
    coefficient that Panicker et al. fit to measured speeds of void-fraction
    waves; the force is taken as the divergence of the stress, which adds
    \f$-G \nabla K\f$. K is zero where \f$\alpha\f$ is below 0.001.

    Reference
    \verbatim
        "On the hyperbolicity of the two-fluid model for gas-liquid bubbly
        flows"
        N Panicker, A Passalacqua, R O Fox
        Applied Mathematical Modelling
        Volume 57, Pages 432-447, 2018
    \endverbatim

Usage
    \verbatim
    fluidMediatedStress
    (
        (air in water)
        {
            type    Panicker;
            Cdis    4.544;
        }
    );
    \endverbatim

    \table
        Property | Description                   | Required | Default
        Cdis     | coefficient of the dispersion | no       | 4.544
    \endtable

    Panicker et al. give Cdis = 4.5455.

    The drag list of the phase properties must hold a model of the same
    pair.

Note
    The divergence form is not hyperbolic at every state: in one dimension,
    with the virtual-mass force, its characteristics are complex at a
    volume fraction of 0.001 and a slip of a hundred times the terminal
    slip.

SourceFiles
    Panicker.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferPanicker_H
#define interfacialTransferPanicker_H

#include "fluidMediatedStressModel.H"
#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace fluidMediatedStressModels
{

/*---------------------------------------------------------------------------*\
                          Class Panicker Declaration
\*---------------------------------------------------------------------------*/

class Panicker
:
    public fluidMediatedStressModel
{
    // Private data

        //- Coefficient of the dispersion
        const dimensionedScalar Cdis_;

        //- Drag model of the same pair
        autoPtr<dragModel> drag_;


public:

    //- Runtime type information
    TypeName("Panicker");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        Panicker(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~Panicker();


    // Member Functions

        //- Stress per unit of G of the dispersed node of the pair, on its
        //  slip [Pa]
        virtual tmp<volScalarField> K(const orderedPair& pair) const;

        //- G(alpha) = alpha^2/2 - a alpha^3/3 + b alpha^4/4
        virtual tmp<volScalarField> G(const volScalarField& alpha) const;

        //- G'(alpha) = alpha (1 - a alpha + b alpha^2)
        virtual tmp<volScalarField> dGdAlpha
        (
            const volScalarField& alpha
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidMediatedStressModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
