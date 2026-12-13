/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2023 Alberto Passalacqua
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
    Foam::noFluxFvQuadraturePatch

Description
    Abstract class for the advection of a velocity moment set.

SourceFiles
    noFluxFvQuadraturePatch.C
    noFluxFvQuadraturePatchI.H

\*---------------------------------------------------------------------------*/

#ifndef noFluxFvQuadraturePatch_H
#define noFluxFvQuadraturePatch_H

#include "fvQuadraturePatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class noFluxFvQuadraturePatch Declaration
\*---------------------------------------------------------------------------*/

class noFluxFvQuadraturePatch
:
    public fvQuadraturePatch
{
public:

    //- Runtime type information
    TypeName("noFlux");


    // Constructors

        //- Construct from velocityMomentSet
        noFluxFvQuadraturePatch
        (
            const fvPatch& patch,
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            PtrList<surfaceVelocityNode>& nodesOwn,
            PtrList<surfaceVelocityNode>& nodesNei
        );


    //- Destructor
    virtual ~noFluxFvQuadraturePatch();

    // Member Functions

        //- Update boundary flux
        virtual void update();

        //- No node leaves through the patch
        virtual bool outflow() const
        {
            return false;
        }

        //- No node of the patch enters through its faces
        virtual bool patchNodesEnter() const
        {
            return false;
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
