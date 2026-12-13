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
    Foam::interfacialTransfer::dragModels::segregated

Description
    Drag between two phases that are both continuous, on the interface
    given by the gradient of the volume fraction, after Marschall (2011).
    The pair is unordered: its dispersed side is the node of the first
    phase. With the indicator \f$I = \alpha_1/\max(\alpha_1 + \alpha_2,
    \alpha_r)\f$ of the first phase, times the share of the node of the
    second phase among its nodes,

    \f[
        K = \lambda |\nabla I|^2 \mu_I,
        \qquad
        \lambda = m Re_I + n \frac{\mu_{\alpha I}}{\mu_I},
        \qquad
        Re_I = \frac{\rho |U_1 - U_2|}{|\nabla I| \mu_I}
    \f]

    with \f$\mu_I = \mu_1 \mu_2/(\mu_1 + \mu_2)\f$, \f$\mu_{\alpha I} =
    \alpha_1 \mu_1 \alpha_2 \mu_2/(\max(\alpha_1, \alpha_{r,1}) \mu_1 +
    \max(\alpha_2, \alpha_{r,2}) \mu_2)\f$, \f$\rho\f$ the density of the
    mixture of the two phases, \f$\alpha_{r,i}\f$ the residual volume
    fractions and \f$\alpha_r\f$ their sum. \f$|\nabla I|\f$ is at least
    \f$\alpha_r/L\f$, L the cube root of the cell volume.

    Reference
    \verbatim
        "Towards the numerical simulation of multi-scale two-phase flows"
        H Marschall
        PhD Thesis, TU Munich, 2011
    \endverbatim

Usage
    \verbatim
    drag
    (
        (air and water)
        {
            type            segregated;
            m               0.5;
            n               8;

            swarmCorrection
            {
                type        none;
            }
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        m        | Coefficient of the Reynolds number   | yes      |
        n        | Coefficient of the viscosity ratio   | yes      |
    \endtable

SourceFiles
    segregated.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSegregated_H
#define interfacialTransferSegregated_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{

/*---------------------------------------------------------------------------*\
                         Class segregated Declaration
\*---------------------------------------------------------------------------*/

class segregated
:
    public dragModel
{
    // Private data

        //- Coefficient of the Reynolds number of the interface
        const dimensionedScalar m_;

        //- Coefficient of the ratio of the viscosities
        const dimensionedScalar n_;


public:

    //- Runtime type information
    TypeName("segregated");


    // Constructors

        //- Construct from the dictionary of the model
        segregated
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~segregated();


    // Member Functions

        //- Not defined: the model gives its coefficient itself
        virtual tmp<volScalarField> CdRe(const orderedPair& pair) const;

        //- Coefficient of the pair
        virtual tmp<volScalarField> K(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace dragModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
