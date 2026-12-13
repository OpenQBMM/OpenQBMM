/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2016-2018 by Alberto Passalacqua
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
    Foam::mixingSubModels::mixingKernels::IEM

Description
    Interaction by exchange with the mean mixing model. Every coordinate
    relaxes to its mean at the rate \f$C_\phi \varepsilon/(2 k)\f$, so that
    the moment of orders \f$\mathbf{k}\f$ of a distribution of any number of
    coordinates has the source
    \f[
        S_{\mathbf{k}} = - \frac{C_\phi}{2} \frac{\varepsilon}{k}
            \sum_i k_i
            \left(
                m_{\mathbf{k}}
              - \langle \phi_i \rangle m_{\mathbf{k} - \mathbf{e}_i}
            \right),
    \f]
    closed in the moments, and the variance of every coordinate decays at
    \f$C_\phi \varepsilon/k\f$.

    Reference
    \verbatim
        "Computational Models for Turbulent Reacting Flows"
        R O Fox
        Cambridge University Press, 2003
    \endverbatim

SourceFiles
    IEM.C

\*---------------------------------------------------------------------------*/

#ifndef IEM_H
#define IEM_H

#include "mixingKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace mixingSubModels
{
namespace mixingKernels
{

/*---------------------------------------------------------------------------*\
                           Class IEM Declaration
\*---------------------------------------------------------------------------*/

class IEM
:
    public mixingKernel
{
public:

        //- Runtime type information
        TypeName("IEM");


    // Constructors

        //- Construct from components
        IEM
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const UPtrList<const volScalarField>& moments
        );


    //- Destructor
    virtual ~IEM();


    // Member Functions

        //- Cell-based mixing kernel
        virtual scalar mixingSource
        (
            const labelList& momentOrder,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace mixingKernels
} // End namespace mixingSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
