/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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
    Foam::interfacialTransfer::wallLubricationModel

Description
    Base class of the wall lubrication force, which keeps a node of a
    dispersed phase off the walls. The force per unit volume of the mixture
    on the node is

    \f[
        F = -\alpha_d F_i
    \f]

    and the phase around it receives -F. A model gives \f$F_i\f$ along the
    normal n of the nearest wall, which points into the wall: a positive
    \f$F_i \cdot n\f$ pushes the node away from the wall. The distance to
    the walls and their normal are those of the wall distance of the mesh;
    \f$F_i\f$ on a wall patch is that of the cell next to it.

Usage
    \verbatim
    wallLubrication
    (
        (air in water)
        {
            type    Antal;
            Cw1     -0.01;
            Cw2     0.05;
        }
    );
    \endverbatim

    The wall distance must give the normal, in system/fvSchemes:
    \verbatim
    wallDist
    {
        method      meshWave;
        nRequired   yes;
    }
    \endverbatim

SourceFiles
    wallLubricationModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferWallLubricationModel_H
#define interfacialTransferWallLubricationModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                     Class wallLubricationModel Declaration
\*---------------------------------------------------------------------------*/

class wallLubricationModel
{
protected:

    // Protected data


public:

    //- The field the model gives
    typedef volVectorField fieldType;

    //- Runtime type information
    TypeName("wallLubricationModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            wallLubricationModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of what the model gives
        static const dimensionSet dimK;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        wallLubricationModel(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~wallLubricationModel();


    // Selectors

        //- Select from the dictionary of the model and its pair
        static autoPtr<wallLubricationModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- The force per unit volume of the dispersed node of the pair,
        //  along the normal of the nearest wall
        virtual tmp<volVectorField> Fi(const orderedPair& pair) const = 0;

        //- The force on the dispersed node of the pair
        virtual tmp<volVectorField> K(const orderedPair& pair) const;


protected:

    // Protected Member Functions

        //- Distance to the nearest wall
        const volScalarField& yWall(const fvMesh& mesh) const;

        //- Normal of the nearest wall
        const volVectorField& nWall(const fvMesh& mesh) const;

        //- The force on the wall patches set to that of the cells next to
        //  them
        tmp<volVectorField> zeroGradWalls(tmp<volVectorField> tFi) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
