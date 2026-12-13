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
    Foam::nucleiPopulation

Description
    A population of bubbles a step of kineticBubbleFoam adds to the
    bubbles (bubbleSources): the nuclei of a supersaturated or superheated
    liquid (bubbleNucleation) or the bubbles of the boiling walls. Per
    cell it holds their number per unit volume and time N, the mass of one
    m, their sensible enthalpy h, and their mass per unit volume and time
    G, which the liquid gives up, with the derivative of G with respect to
    the pressure where the rate follows the pressure within the step (the
    nucleation; zero for the walls). The bubbles are of one species of the
    gas. The enthalpy the liquid gives up with them is
    \f$ G (h + \Delta H_c) \f$, with \f$ \Delta H_c \f$ the enthalpy of
    formation of that species in the gas less that of the liquid species it
    comes from.

    The fields are built at zero and are not registered; the models return
    the object by value.

SourceFiles
    nucleiPopulation.H

\*---------------------------------------------------------------------------*/

#ifndef nucleiPopulation_H
#define nucleiPopulation_H

#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class nucleiPopulation Declaration
\*---------------------------------------------------------------------------*/

class nucleiPopulation
{
    // Private Data

        //- Species of the gas the bubbles are made of
        word species_;


    // Private Member Functions

        //- A field of the population at zero, not registered
        static volScalarField newField
        (
            const word& name,
            const word& population,
            const fvMesh& mesh,
            const dimensionSet& dims
        )
        {
            return volScalarField
            (
                IOobject
                (
                    IOobject::groupName(name, population),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh,
                dimensionedScalar(dims, 0)
            );
        }


public:

    // Public Data

        //- Number of bubbles per unit volume and time [1/m^3/s]
        volScalarField N;

        //- Mass of one bubble [kg]
        volScalarField m;

        //- Their sensible enthalpy [J/kg]
        volScalarField h;

        //- Their mass per unit volume and time [kg/m^3/s]
        volScalarField G;

        //- Derivative of G with respect to the pressure [kg/m^3/s/Pa]
        volScalarField dGdp;


    // Constructors

        //- Construct at zero on the mesh, named population, of the species
        //  of the gas named
        nucleiPopulation
        (
            const word& population,
            const fvMesh& mesh,
            const word& species
        )
        :
            species_(species),
            N(newField("N", population, mesh, inv(dimVolume*dimTime))),
            m(newField("m", population, mesh, dimMass)),
            h(newField("h", population, mesh, dimEnergy/dimMass)),
            G(newField("G", population, mesh, dimDensity/dimTime)),
            dGdp
            (
                newField
                (
                    "dGdp",
                    population,
                    mesh,
                    dimDensity/dimTime/dimPressure
                )
            )
        {}


    // Member Functions

        //- Species of the gas the bubbles are made of
        const word& species() const
        {
            return species_;
        }

        //- Enthalpy the liquid gives up with them [W/m^3], G (h + dHc),
        //  dHc the heat of solution, or the latent heat of the solvent
        tmp<volScalarField> enthalpyRate(const scalar dHc) const
        {
            return G*(h + dimensionedScalar(dimEnergy/dimMass, dHc));
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
