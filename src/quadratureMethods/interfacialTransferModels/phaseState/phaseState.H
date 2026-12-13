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
    Foam::interfacialTransfer::phaseState
    Foam::interfacialTransfer::orderedPair

Description
    The fields of one side of an interface that an interfacial transfer
    model takes: one node of a phase, or a whole phase of a single node.
    The models are functions of these fields alone, so that a solver can
    pair the nodes of a quadrature with the phase around them. A phaseState
    holds references to fields the caller keeps alive:

    - alpha, phaseAlpha: the volume fraction of the node and of its whole
      phase, on which the blending and the shares of the nodes are taken;
    - d, U, rho, nu: the diameter and velocity of the node, the density
      and kinematic viscosity of its phase;
    - kappa, Cp, D: the thermal conductivity, heat capacity and molecular
      diffusivity of the species, for heat and mass transfer (optional);
    - nut: the turbulent viscosity, set by setTurbulentViscosity (optional);

    with the name of the phase, which names the blending thresholds, its
    residual volume fraction and its number of nodes. An orderedPair is a
    node of one phase dispersed in another. Its alpha() is that of the
    dispersed side shared among the nodes of the phase around it,
    \f$\alpha = \alpha_d \alpha_c/\max(\alpha_{p,c}, \alpha_{r,c})\f$, with
    \f$\alpha_c\f$ the fraction of a node of the continuous phase and
    \f$\alpha_{p,c}\f$, \f$\alpha_{r,c}\f$ the fraction and residual
    fraction of that phase.

SourceFiles
    phaseState.H

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferPhaseState_H
#define interfacialTransferPhaseState_H

#include "volFields.H"
#include "dimensionedScalar.H"
#include "gravityMeshObject.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                         Class phaseState Declaration
\*---------------------------------------------------------------------------*/

class phaseState
{
    // Private data

        //- Name of the phase
        const word name_;

        //- Volume fraction of the node
        const volScalarField& alpha_;

        //- Volume fraction of the whole phase
        const volScalarField& phaseAlpha_;

        //- Diameter of the node
        const volScalarField& d_;

        //- Velocity of the node
        const volVectorField& U_;

        //- Density of the phase
        const volScalarField& rho_;

        //- Kinematic viscosity of the phase
        const volScalarField& nu_;

        //- Thermal conductivity of the phase, where it is given
        const volScalarField* kappaPtr_;

        //- Heat capacity at constant pressure, where it is given
        const volScalarField* CpPtr_;

        //- Molecular diffusivity of the species in the phase, where given
        const volScalarField* DPtr_;

        //- Turbulent viscosity of the phase, where set
        const volScalarField* nutPtr_;

        //- Volume fraction below which the phase is taken as absent
        const dimensionedScalar residualAlpha_;

        //- Number of nodes of the phase
        const label nNodes_;


public:

    // Constructors

        //- Construct from the fields of the node and of its phase
        phaseState
        (
            const word& name,
            const volScalarField& alpha,
            const volScalarField& phaseAlpha,
            const volScalarField& d,
            const volVectorField& U,
            const volScalarField& rho,
            const volScalarField& nu,
            const dimensionedScalar& residualAlpha,
            const label nNodes
        )
        :
            name_(name),
            alpha_(alpha),
            phaseAlpha_(phaseAlpha),
            d_(d),
            U_(U),
            rho_(rho),
            nu_(nu),
            kappaPtr_(nullptr),
            CpPtr_(nullptr),
            DPtr_(nullptr),
            nutPtr_(nullptr),
            residualAlpha_(residualAlpha),
            nNodes_(nNodes)
        {}

        //- Construct from the fields of the node and of its phase, with the
        //  thermal conductivity and the heat capacity, for heat transfer
        phaseState
        (
            const word& name,
            const volScalarField& alpha,
            const volScalarField& phaseAlpha,
            const volScalarField& d,
            const volVectorField& U,
            const volScalarField& rho,
            const volScalarField& nu,
            const volScalarField& kappa,
            const volScalarField& Cp,
            const dimensionedScalar& residualAlpha,
            const label nNodes
        )
        :
            name_(name),
            alpha_(alpha),
            phaseAlpha_(phaseAlpha),
            d_(d),
            U_(U),
            rho_(rho),
            nu_(nu),
            kappaPtr_(&kappa),
            CpPtr_(&Cp),
            DPtr_(nullptr),
            nutPtr_(nullptr),
            residualAlpha_(residualAlpha),
            nNodes_(nNodes)
        {}

        //- Construct from the fields of the node and of its phase, with the
        //  thermal properties and the molecular diffusivity of the species,
        //  for mass transfer
        phaseState
        (
            const word& name,
            const volScalarField& alpha,
            const volScalarField& phaseAlpha,
            const volScalarField& d,
            const volVectorField& U,
            const volScalarField& rho,
            const volScalarField& nu,
            const volScalarField& kappa,
            const volScalarField& Cp,
            const volScalarField& D,
            const dimensionedScalar& residualAlpha,
            const label nNodes
        )
        :
            name_(name),
            alpha_(alpha),
            phaseAlpha_(phaseAlpha),
            d_(d),
            U_(U),
            rho_(rho),
            nu_(nu),
            kappaPtr_(&kappa),
            CpPtr_(&Cp),
            DPtr_(&D),
            nutPtr_(nullptr),
            residualAlpha_(residualAlpha),
            nNodes_(nNodes)
        {}


    // Member Functions

        //- Name of the phase
        const word& name() const
        {
            return name_;
        }

        //- Volume fraction of the node
        const volScalarField& alpha() const
        {
            return alpha_;
        }

        //- Volume fraction of the whole phase
        const volScalarField& phaseAlpha() const
        {
            return phaseAlpha_;
        }

        //- Diameter of the node
        const volScalarField& d() const
        {
            return d_;
        }

        //- Velocity of the node
        const volVectorField& U() const
        {
            return U_;
        }

        //- Density of the phase
        const volScalarField& rho() const
        {
            return rho_;
        }

        //- Kinematic viscosity of the phase
        const volScalarField& nu() const
        {
            return nu_;
        }

        //- Whether the state carries the thermal properties
        bool thermal() const
        {
            return kappaPtr_ && CpPtr_;
        }

        //- Thermal conductivity of the phase
        const volScalarField& kappa() const
        {
            if (!kappaPtr_)
            {
                FatalErrorInFunction
                    << "The state of phase " << name_ << " was built "
                    << "without its thermal conductivity, which a model of "
                    << "heat transfer needs." << nl << exit(FatalError);
            }

            return *kappaPtr_;
        }

        //- Molecular diffusivity of the species in the phase
        const volScalarField& D() const
        {
            if (!DPtr_)
            {
                FatalErrorInFunction
                    << "The state of phase " << name_ << " was built "
                    << "without the diffusivity of its species, which a "
                    << "model of mass transfer needs." << nl
                    << exit(FatalError);
            }

            return *DPtr_;
        }

        //- Heat capacity at constant pressure
        const volScalarField& Cp() const
        {
            if (!CpPtr_)
            {
                FatalErrorInFunction
                    << "The state of phase " << name_ << " was built "
                    << "without its heat capacity, which a model of heat "
                    << "transfer needs." << nl << exit(FatalError);
            }

            return *CpPtr_;
        }

        //- Set the turbulent viscosity of the phase, for turbulent
        //  dispersion
        void setTurbulentViscosity(const volScalarField& nut)
        {
            nutPtr_ = &nut;
        }

        //- Whether the state carries the turbulent viscosity of its phase
        bool turbulent() const
        {
            return nutPtr_ != nullptr;
        }

        //- Turbulent viscosity of the phase
        const volScalarField& nut() const
        {
            if (!nutPtr_)
            {
                FatalErrorInFunction
                    << "The state of phase " << name_ << " was built "
                    << "without its turbulent viscosity, which a model of "
                    << "turbulent dispersion needs." << nl << exit(FatalError);
            }

            return *nutPtr_;
        }

        //- Volume fraction below which the phase is taken as absent
        const dimensionedScalar& residualAlpha() const
        {
            return residualAlpha_;
        }

        //- Number of nodes of the phase
        label nNodes() const
        {
            return nNodes_;
        }

        //- The mesh
        const fvMesh& mesh() const
        {
            return alpha_.mesh();
        }
};


/*---------------------------------------------------------------------------*\
                        Class orderedPair Declaration
\*---------------------------------------------------------------------------*/

class orderedPair
{
    // Private data

        //- The node that is dispersed
        const phaseState& dispersed_;

        //- The phase around it
        const phaseState& continuous_;


public:

    // Constructors

        //- Construct from the dispersed node and the phase around it
        orderedPair
        (
            const phaseState& dispersed,
            const phaseState& continuous
        )
        :
            dispersed_(dispersed),
            continuous_(continuous)
        {}


    // Member Functions

        //- The node that is dispersed
        const phaseState& dispersed() const
        {
            return dispersed_;
        }

        //- The phase around it
        const phaseState& continuous() const
        {
            return continuous_;
        }

        //- The mesh
        const fvMesh& mesh() const
        {
            return dispersed_.mesh();
        }

        //- Volume fraction of the dispersed side, times the share of the
        //  continuous node among the nodes of its phase where that phase
        //  has several, so that the dispersed side is counted once
        tmp<volScalarField> alpha() const
        {
            if (continuous_.nNodes() > 1)
            {
                return
                    dispersed_.alpha()*continuous_.alpha()
                   /max(continuous_.phaseAlpha(), continuous_.residualAlpha());
            }

            return dispersed_.alpha();
        }

        //- Magnitude of the velocity of the node relative to its phase
        tmp<volScalarField> magUr() const
        {
            return mag(dispersed_.U() - continuous_.U());
        }

        //- Reynolds number of the node in the phase around it
        tmp<volScalarField> Re() const
        {
            return magUr()*dispersed_.d()/continuous_.nu();
        }

        //- Eotvos number of a bubble of diameter d of the node in the
        //  phase around it, with the surface tension of the two and gravity
        tmp<volScalarField> Eo
        (
            const volScalarField& d,
            const dimensionedScalar& sigma,
            const dimensionedVector& g
        ) const
        {
            return
                mag(dispersed_.rho() - continuous_.rho())*mag(g)*sqr(d)/sigma;
        }

        //- Eotvos number of the node
        tmp<volScalarField> Eo
        (
            const dimensionedScalar& sigma,
            const dimensionedVector& g
        ) const
        {
            return Eo(dispersed_.d(), sigma, g);
        }
};


//- The gravity of the case, constant/g, read once for the run
inline const dimensionedVector& g(const orderedPair& pair)
{
    return meshObjects::gravity::New(pair.mesh().time());
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
