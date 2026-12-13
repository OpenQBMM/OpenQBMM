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
    Foam::momentGenerationSubModels::mixtureFractionStreams

Description
    Generates the moments of a mixture fraction and of the compositions
    conditioned on it, for two streams that mix without reacting.

    The mixture fraction \f$ \xi \f$ is the mass fraction of the stream at
    \f$ \xi = 1 \f$. Mixing alone leaves every composition, and the absolute
    enthalpy where the distribution carries it last, linear in \f$ \xi \f$:
    \f[
        \langle \xi^k Y_j \rangle = Y_{j,1} m_{k+1} + Y_{j,0} (m_k - m_{k+1}),
    \f]
    with \f$ m_k = \langle \xi^k \rangle \f$, exact for the moment set of a
    quadrature of conditional means; a set with any other moment is
    rejected. The enthalpies of the streams are those of the thermo of the
    case at its mean pressure. The species are the entry species or those
    of the foamChemistryFile of the case; a stream gives its mass fractions
    by name and its temperature T, read only with the enthalpy, as the
    chemistry reaction model reads them. The distribution of \f$ \xi \f$,
    uniform over the internal field, a patch or a region, is beta (mean
    \f$ \mu \f$, variance \f$ 0 < \sigma^2 < \mu (1 - \mu) \f$), delta (one
    value) or nodes (weights and abscissae in [0, 1]). The mean mass
    fraction of every species is written as well.

Usage
    \verbatim
    mixing
    {
        type                mixtureFractionStreams;
        weightDimension     [0 0 0 0 0 0 0];
        abscissaDimension   [0 0 0 0 0 0 0];

        species             (O2 H2O CH4 CO2 N2);    // or from the thermo

        streams
        {
            xi0 { T 1200; Y { O2 0.233; N2 0.767; } }
            xi1 { T 300;  Y { CH4 1; } }
        }

        internal    { distribution beta; mean 0.1; variance 0.04; }
        airInlet    { distribution delta; value 0; }
        fuelInlet   { distribution delta; value 1; }
    }
    \endverbatim

Note
    The moments of the enthalpy are an energy per unit mass, whatever
    abscissaDimension says.

    Where the case has no mass fraction fields yet, they are first written
    with the composition of the stream at \f$ \xi = 0 \f$.

SourceFiles
    mixtureFractionStreams.C

\*---------------------------------------------------------------------------*/

#ifndef mixtureFractionStreams_H
#define mixtureFractionStreams_H

#include "momentGenerationModel.H"
#include "fluidThermo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{

/*---------------------------------------------------------------------------*\
                  Class mixtureFractionStreams Declaration
\*---------------------------------------------------------------------------*/

class mixtureFractionStreams
:
    public momentGenerationModel
{
    // Private data

        //- Species of the case, which are the compositions in their order
        wordList species_;

        //- Composition of the stream at xi = 0
        scalarField Y0_;

        //- Composition of the stream at xi = 1
        scalarField Y1_;

        //- For every moment, the order of the mixture fraction
        labelList xiOrder_;

        //- For every moment, the composition it is first order in, -1 for
        //  a moment of the mixture fraction alone, and the number of
        //  species for a moment of the enthalpy
        labelList composition_;

        //- Whether the distribution carries the enthalpy
        const bool carriesEnthalpy_;

        //- Thermophysical model of the case, built for the data of its
        //  species
        autoPtr<fluidThermo> thermoPtr_;

        //- Absolute enthalpy of the stream at xi = 0 [J/kg]
        scalar h0_;

        //- Absolute enthalpy of the stream at xi = 1 [J/kg]
        scalar h1_;


    // Private Member Functions

        //- Return the species of the dictionary, or of the chemistry file
        //  the thermophysical properties of the case name
        wordList readSpecies(const dictionary& dict) const;

        //- Return the composition of a stream
        scalarField readStream(const dictionary& dict) const;

        //- Build the thermophysical model of the case, writing the mass
        //  fractions it reads where the case does not have them yet, and
        //  compute the absolute enthalpies of the streams from it
        void readStreamEnthalpies(const dictionary& streams);

        //- Return the moments of the mixture fraction up to an order, for
        //  the distribution of a dictionary
        scalarList mixtureFractionMoments
        (
            const dictionary& dict,
            const label maxOrder
        ) const;

        //- Set every moment to its uniform value over a number of values
        void setMoments(const dictionary& dict, const label size);


public:

    //- Runtime type information
    TypeName("mixtureFractionStreams");


    // Constructors

        //- Construct from components
        mixtureFractionStreams
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentOrders,
            const label nNodes
        );


    //- Destructor
    virtual ~mixtureFractionStreams();


    // Member Functions

        //- Update the moments of the internal field or of a patch
        virtual void updateMoments
        (
            const dictionary& dict,
            const label patchi = -1
        );

        //- Update the moments of a set of cells
        virtual void updateMoments
        (
            const dictionary& dict,
            const labelList& cells
        );

        //- Write the mean mass fraction of every species
        virtual void writeDerivedFields
        (
            const mappedPtrList<volScalarField>& moments
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace momentGenerationSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
