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
    Foam::massTransferRates

Description
    What an exchange of mass between the bubbles and the liquid of
    kineticBubbleFoam gives the liquid over a step (bubbleSources):

    - Gamma, the mass the liquid receives per unit volume and time,
      negative where it gives mass up;
    - HGamma, the enthalpy that mass brings;
    - dmdtdp, the derivative of Gamma with respect to the pressure, for the
      pressure equation of the next step, where the exchange follows the
      pressure within the step (the thermal evaporation; zero for the
      dissolution and for the diffusion form of the evaporation);
    - keptShares, where the exchange relaxes the enthalpy of the nodes
      towards the interface (the thermal evaporation), the share of a heat
      given a node before the exchange that its gas keeps through it, which
      the pressure equation of the next step takes for the volume the work
      of the pressure gives the gas; empty otherwise, every node keeping it
      all.

    The fields are built at zero and are not registered; the models return
    the object by value.

SourceFiles
    massTransferRates.H

\*---------------------------------------------------------------------------*/

#ifndef massTransferRates_H
#define massTransferRates_H

#include "volFields.H"
#include "PtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class massTransferRates Declaration
\*---------------------------------------------------------------------------*/

class massTransferRates
{
    // Private Member Functions

        //- A field of the exchange at zero, not registered
        static volScalarField newField
        (
            const word& name,
            const word& exchange,
            const fvMesh& mesh,
            const dimensionSet& dims
        )
        {
            return volScalarField
            (
                IOobject
                (
                    IOobject::groupName(name, exchange),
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

        //- Mass the liquid receives per unit volume and time [kg/m^3/s]
        volScalarField Gamma;

        //- Enthalpy it brings per unit volume and time [W/m^3]
        volScalarField HGamma;

        //- Derivative of Gamma with respect to the pressure [kg/m^3/s/Pa]
        volScalarField dmdtdp;

        //- Share of a heat given before the exchange that the gas of every
        //  node keeps through it; empty where the exchange does not relax
        //  the nodes towards the interface
        PtrList<volScalarField> keptShares;


    // Constructors

        //- Construct at zero on the mesh, named exchange
        massTransferRates(const word& exchange, const fvMesh& mesh)
        :
            Gamma(newField("Gamma", exchange, mesh, dimDensity/dimTime)),
            HGamma(newField("HGamma", exchange, mesh, dimPower/dimVolume)),
            dmdtdp
            (
                newField
                (
                    "dmdtdp",
                    exchange,
                    mesh,
                    dimDensity/dimTime/dimPressure
                )
            )
        {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
