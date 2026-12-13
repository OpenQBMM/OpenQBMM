/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2026 Alberto Passalacqua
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
    Foam::reflectiveFvQuadraturePatch

Description
    Abstract class for the advection of a velocity moment set.

SourceFiles
    reflectiveFvQuadraturePatch.C

\*---------------------------------------------------------------------------*/

#ifndef reflectiveFvQuadraturePatch_H
#define reflectiveFvQuadraturePatch_H

#include "fvQuadraturePatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class reflectiveFvQuadraturePatch Declaration
\*---------------------------------------------------------------------------*/

class reflectiveFvQuadraturePatch
:
    public fvQuadraturePatch
{
protected:
    // Protected data

        //- Coefficient of restitution
        scalar ew_;

        //- Return the wall tangential velocity
        virtual tmp<vectorField> wallTangentVelocity
        (
            const vectorField& U,
            const vectorField& n
        ) const;

public:

    //- Runtime type information
    TypeName("reflective");


    // Constructors

        //- Construct from velocityMomentSet
        reflectiveFvQuadraturePatch
        (
            const fvPatch& patch,
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            PtrList<surfaceVelocityNode>& nodesOwn,
            PtrList<surfaceVelocityNode>& nodesNei
        );


    //- Destructor
    virtual ~reflectiveFvQuadraturePatch();

    // Member Functions

        //- Coefficient of restitution of the wall
        scalar e() const
        {
            return ew_;
        }

        //- Update boundary flux
        virtual void update();

        //- The inner side of the faces carries the nodes of the cells
        virtual bool cellSide() const
        {
            return true;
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
