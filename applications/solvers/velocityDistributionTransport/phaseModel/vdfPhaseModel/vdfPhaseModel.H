/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
2019-04-29 Jeff Heylmun:    Added population balance model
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
    Foam::vdf::vdfPhaseModel

Description
    Phase model of a dispersed phase described by its velocity distribution,
    or by its joint distribution of size and velocity, whose moments are
    transported by the population balance model of
    constant/populationBalanceProperties on a velocity quadrature.

    The mean velocity, the velocity covariance and the granular temperature
    of the phase follow from the velocity moments:

    \f[
        U_i = \frac{M_{e_i}}{M_0},
        \qquad
        \Sigma_{ij} = \frac{M_{e_i + e_j}}{M_0} - U_i U_j,
        \qquad
        \Theta = \frac{1}{3} \mathrm{tr}(\Sigma)
    \f]

    where \f$ M_{e_i} \f$ is the moment of first order in the velocity
    component i. \f$ \Sigma \f$ and \f$ \Theta \f$ are computed where the
    moment set holds moments of second order in the velocity. Where the
    distribution carries a size, the weights are volume fractions
    (dimensionless) or number densities, and the size abscissa is a length,
    a volume or a mass; the volume fraction and the diameter of the phase and
    of every node follow from them, the diameter bounded below by minD. A
    particle is a sphere (quadratureNode): of diameter d and volume
    pi d^3/6 on a length, of diameter (6 v/pi)^(1/3) on a volume v or a mass
    rho v. The volume fraction of the phase is the moment of order zero for
    volume fractions, and for number densities pi M_3/6 on a length, M_1 on
    a volume and M_1/rho on a mass, M_k the moment of order k in the size.

SourceFiles
    vdfPhaseModel.C

\*---------------------------------------------------------------------------*/

#ifndef vdfPhaseModel_H
#define vdfPhaseModel_H

#include "phaseModel.H"
#include "populationBalanceModel.H"
#include "quadratureApproximations.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace vdf
{

/*---------------------------------------------------------------------------*\
                           Class vdfPhaseModel Declaration
\*---------------------------------------------------------------------------*/

class vdfPhaseModel
:
    public phaseModel
{
protected:
    // Protected data

        //- Types of the size abscissa
        enum sizeTypeEnum
        {
            length,
            volume,
            mass
        };

        //- Types of the moment set: the weight and the size abscissa
        enum momentSetTypeEnum
        {
            volumeFractionLength,
            volumeFractionVolume,
            volumeFractionMass,
            numberDensityLength,
            numberDensityVolume,
            numberDensityMass
        };

        //- Population balance dictionary
        IOdictionary pbeDict_;

        //- Population balance model
        autoPtr<populationBalanceModel> populationBalance_;

        //- Reference to the velocity quadrature
        velocityQuadratureApproximation& quadrature_;

        //- Compute the velocity covariance and the granular temperature:
        //  the moment set holds moments of second order in the velocity
        bool computeVariance_;

        //- Velocity covariance tensor
        tmp<volTensorField> sigma_;

        //- Granular temperature, a third of the trace of the covariance
        tmp<volScalarField> Theta_;

        //- Lower bound of the diameter [m]
        dimensionedScalar minD_;

        //- Index of the size among the abscissae, -1 without size
        label sizeIndex_;

        //- Moment set type, a momentSetTypeEnum
        label momentSetType_;

        //- The weights are volume fractions, the moment of order zero the
        //  volume fraction of the phase
        bool m0VolumeFraction_;

        //- Size abscissa type, a sizeTypeEnum
        label sizeType_;

        //- Orders of the moment that gives the volume fraction of the phase
        labelList volumeFractionMoment_;

        //- Orders of the moment of first order in the size
        labelList sizeMoment_;

public:

    // Constructors

        //- Construct from mesh, dictionary and phase name
        vdfPhaseModel
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName
        );

        //- Return clone
        autoPtr<vdfPhaseModel> clone() const;


    //- Destructor
    virtual ~vdfPhaseModel();


    // Member Functions

        //- Return the number of nodes
        virtual label nNodes() const;

        //- Return the volume fraction of node nodei, of the phase for -1
        virtual tmp<volScalarField> volumeFraction
        (
            const label nodei = -1
        ) const;

        //- Return the diameter of node nodei, the mean diameter for -1
        virtual tmp<volScalarField> d(const label nodei = -1) const;

        //- Constant access to the velocity of node nodei, the mean velocity
        //  for -1
        virtual const volVectorField& U(const label nodei = -1) const;

        //- Non-const access to the velocity of node nodei, the mean
        //  velocity for -1
        virtual volVectorField& U(const label nodei = -1);

        //- Deviation of velocity nodei from the mean, zero for -1
        virtual tmp<volVectorField> Vs(const label nodei = -1) const;

        //- Solve the population balance model and update the mean velocity,
        //  the fluxes, the volume fraction and the diameter of the phase
        virtual void solve();

        //- Compute the moments from the nodes, and the mean velocity, the
        //  covariance, the volume fraction and the diameter from the moments
        virtual void correct();

        //- Relative transport of moments; nothing here
        virtual void relativeTransport();

        //- Average transport of moments; nothing here
        virtual void averageTransport();

        //- Solve the change of the size moments by breakup and coalescence;
        //  nothing here
        virtual void solveSource();

        //- Return the largest Courant number for which the transport of the
        //  moments is realizable, that of the population balance model
        virtual scalar realizableCo() const;

        //- Return the factor on the present time step up to which the
        //  transport of the moments is realizable, that of the population
        //  balance model
        virtual scalar realizableDeltaTFactor() const;

        //- Return the largest Courant number of the quadrature nodes
        virtual scalar CoNum() const;

        //- Read phase properties dictionary
        virtual bool read()
        {
            return true;
        }

        //- Read phase properties dictionary; not supported, returns false
        virtual bool read(const bool readOK)
        {
            return false;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace vdf
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
