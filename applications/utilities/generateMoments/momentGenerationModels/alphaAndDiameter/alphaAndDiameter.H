/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2026 Alberto Passalacqua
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
    Foam::momentGenerationSubModels::alphaAndDiameter

Description
    Generates the moments of a univariate size distribution from the volume
    fraction and the diameter of each node.

    Node i is given in the subdictionary node\<i\> by its diameter
    \f$ d_i \f$ and its share \f$ \alpha_i \f$ of the volume fraction
    \f$ \alpha \f$ of the phase, read from alpha.\<phase\> (one where the field
    is absent). With scale on, the shares are divided by their sum. The
    weight is the number density of spheres of diameter d_i that hold the
    volume fraction of the node,

    \f[
        w_i = \frac{\alpha \alpha_i}{\pi d_i^3/6},
    \f]

    and the abscissa, for a mass-based moment set (massBased, on by
    default), the mass of a particle, \f$ \xi_i = \rho \pi d_i^3/6 \f$,
    where the density \f$ \rho \f$ is the entry rho of the dictionary or,
    without it, that of the thermophysical model of the phase. Otherwise
    the abscissa is the diameter, and the moment of order three is
    6 alpha/pi. A node of zero size has zero weight.

SourceFiles
    alphaAndDiameter.C

\*---------------------------------------------------------------------------*/

#ifndef alphaAndDiameter_H
#define alphaAndDiameter_H

#include "momentGenerationModel.H"
#include "rhoThermo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{

/*---------------------------------------------------------------------------*\
                    Class alphaAndDiameter Declaration
\*---------------------------------------------------------------------------*/

class alphaAndDiameter
:
    public momentGenerationModel
{
protected:

    //- Volume fraction of the phase
    volScalarField alpha_;

    //- Divide the shares of the nodes by their sum
    Switch scale_;

    //- Density of the phase
    volScalarField rho_;

    //- Diameters of the nodes
    List<scalarField> diameters_;

    //- Shares of the volume fraction of the nodes
    List<scalarField> alphas_;

    //- Sum of the shares of the nodes
    scalarField sumAlpha_;

    //- Use the mass of a particle as abscissa, else its diameter
    Switch massBased_;


    // Protected Member Functions

        //- Return the thermophysical model of a phase: a rhoReactionThermo
        //  where its mixture has species, a rhoThermo otherwise
        static autoPtr<rhoThermo> newThermo
        (
            const fvMesh& mesh,
            const word& phaseName
        );

        //- Set the weights and the size of every node from the dictionary,
        //  on the cells or on a patch, all other abscissae zero, without
        //  computing the moments
        void setNodes(const dictionary& dict, const label patchi = -1);

        //- Set the weights and the size of every node on a set of cells
        void setNodes(const dictionary& dict, const labelList& cells);


public:

        //- Runtime type information
        TypeName("alphaAndDiameter");


    // Constructors

        //- Construct from components
        alphaAndDiameter
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentsOrders,
            const label nNodes
        );


    //- Destructor
    virtual ~alphaAndDiameter();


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
