/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::momentGenerationSubModels::alphaAndDiameterVelocity

Description
    Generates the moments of a distribution of size and velocity, and of the
    enthalpy and the composition of the bubbles where the quadrature carries
    them.

    The size and the weight of every node are those of alphaAndDiameter.
    Every node gives its velocity U in its subdictionary, on the cells and on
    every patch with an entry; a node without a subdictionary has zero
    weight. The velocity components are the last three coordinates of a
    node.

    Where the quadrature carries the sensible enthalpy of the bubbles besides
    their size (nScalars 1 in its monoKinetic inversion), every node gives
    its temperature T or its sensible enthalpy h, and the thermophysical
    model of the phase gives the other at the pressure of the phase. In a
    mass-based moment set the mass of a bubble is that of its diameter at the
    density of the gas at its temperature and the pressure, so that the
    volume fraction and the number density of the node are those given.

    Where the quadrature carries the composition of the gas as well
    (nScalars one plus the number of species), every node gives the mass
    fractions of its species in a subdictionary Y, which sum to one; a
    species it does not name has zero mass fraction. The enthalpy of the
    node is the mass-weighted sum of those of its species, its density that
    of their additive volumes, and the temperature of a given enthalpy is
    found by Newton iterations.

Usage
    A node of a bubble carrying its enthalpy:
    \verbatim
    node0
    {
        alpha       uniform 0.33;
        diameter    uniform 3.5e-3;
        T           uniform 350;
        U           uniform (0 0.1 0);
    }
    \endverbatim

    A node of a bubble carrying its enthalpy and its composition:
    \verbatim
    node0
    {
        alpha       uniform 0.5;
        diameter    uniform 4e-3;
        T           uniform 300;
        U           uniform (0 0.02 0);

        Y
        {
            CO2     uniform 1;
        }
    }
    \endverbatim

SourceFiles
    alphaAndDiameterVelocity.C

\*---------------------------------------------------------------------------*/

#ifndef alphaAndDiameterVelocity_H
#define alphaAndDiameterVelocity_H

#include "alphaAndDiameter.H"
#include "rhoThermo.H"
#include "vectorList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{

/*---------------------------------------------------------------------------*\
                    Class alphaAndDiameterVelocity Declaration
\*---------------------------------------------------------------------------*/

class alphaAndDiameterVelocity
:
    public alphaAndDiameter
{
    // Private data

        //- Thermophysical model of the phase, where the bubbles carry their
        //  enthalpy
        autoPtr<rhoThermo> thermo_;


    // Private Member Functions

        //- Set the velocity of every node from the dictionary, and its
        //  enthalpy and composition where the bubbles carry them, on the patch
        //  given, on the cells given, or on all cells (patchi = -1, no cells)
        void setVelocities
        (
            const dictionary& dict,
            const label patchi,
            const labelList& cells
        );


public:

        //- Runtime type information
        TypeName("alphaAndDiameterVelocity");


    // Constructors

        //- Construct from components
        alphaAndDiameterVelocity
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentsOrders,
            const label nNodes
        );


    //- Destructor
    virtual ~alphaAndDiameterVelocity();


    // Member Functions

        //- Update the weights, abscissae and moments from a dictionary, on
        //  the cells (patchi = -1) or on a patch
        virtual void updateMoments
        (
            const dictionary& dict,
            const label patchi = -1
        );

        //- Update the weights, abscissae and moments from a dictionary, on a
        //  set of cells
        virtual void updateMoments
        (
            const dictionary& dict,
            const labelList& cells
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace momentGenerationSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
