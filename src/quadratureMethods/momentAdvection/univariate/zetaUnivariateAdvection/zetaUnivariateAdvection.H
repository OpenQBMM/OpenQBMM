/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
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
    Foam::univariateAdvection::zeta

Description
    Second-order univariate moment advection with the simplified zeta scheme
    for the moments of a distribution supported on R+ or [0, 1].

    The moments are reconstructed on the faces through auxiliary quantities:
    m0 and the zeta_k of the realizability check on R+, the canonical
    moments on [0, 1], each with a Minmod limiter. The limiters are reduced
    in the cells where the moments reconstructed on the faces the flux
    leaves through would leave the cell unrealizable.

    The scheme suits population balance and turbulent mixing applications.

    References
    \verbatim
        "Realizable second-order finite-volume schemes for the advection of
        moment sets of the particle size distribution"
        F Laurent, T. T. Nguyen
        Journal of Computational Physics
        Volume 337, Pages 309-338, 2017
    \endverbatim

    \verbatim
        "A second-order realizable scheme for moment advection on unstructured
        grids"
        A Passalacqua, F Laurent, R. O. Fox
        Computer Physics Communications
        Volume 248, Page 106993, 2020
    \endverbatim

SourceFiles
    zetaUnivariateAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef zetaUnivariateAdvection_H
#define zetaUnivariateAdvection_H

#include "univariateMomentAdvection.H"
#include "supportType.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace univariateAdvection
{

/*---------------------------------------------------------------------------*\
                            Class zeta Declaration
\*---------------------------------------------------------------------------*/

class zeta
:
    public univariateMomentAdvection
{
    // Private data

        //- Reference to zero-order moment field
        const volScalarField& m0_;

        //- Reconstructed m0 (owner)
        surfaceScalarField m0Own_;

        //- Reconstructed m0 (neighbour)
        surfaceScalarField m0Nei_;

        //- Number of zeta_k or p_k values
        label nAuxiliaryFields_;

        //- List of fields of zeta_k or p_k (n fields for n + 1 moments)
        PtrList<volScalarField> auxiliaryFields_;

        //- List of interpolated zeta_k or p_k values (neighbour)
        PtrList<surfaceScalarField> auxiliaryFieldsNei_;

        //- List of interpolated zeta_k or p_k values (owner)
        PtrList<surfaceScalarField> auxiliaryFieldsOwn_;

        //- List of upwind zeta_k or p_k values (neighbour)
        PtrList<surfaceScalarField> auxiliaryFieldsUpwindNei_;

        //- List of upwind zeta_k or p_k values (owner)
        PtrList<surfaceScalarField> auxiliaryFieldsUpwindOwn_;

        //- List of second-order correction for zeta_k or p_k values (neighbour)
        PtrList<surfaceScalarField> auxiliaryFieldsCorrNei_;

        //- List of second-order correction for zeta_k or p_k (owner)
        PtrList<surfaceScalarField> auxiliaryFieldsCorrOwn_;

        //- List of interpolated moments (neighbour)
        PtrList<surfaceScalarField> momentsNei_;

        //- List of interpolated moments (owner)
        PtrList<surfaceScalarField> momentsOwn_;

        //- Field to store the number of faces with outgoing flux per each cell
        mutable labelField nFacesOutgoingFlux_;

        //- Field to store the number of realizable moments in each cell
        mutable labelField nRealizableMoments_;

        //- Field to store the number of realizable m* in each cell
        mutable labelField nRealizableMomentsStar_;

        //- List of limiters for auxiliary fields
        PtrList<surfaceScalarField> limiters_;

        //- List of cell limiters
        PtrList<volScalarField> cellLimiters_;

        //- Zero-order moment below which a cell is treated as empty; the
        //  value of the inversion that produced the moments, so that the
        //  two agree on which cells carry a distribution
        scalar smallM0_;

        //- Value of zeta below which the chain is taken to have ended
        scalar smallZeta_;

        //- Value below which an auxiliary quantity is clipped to zero
        scalar smallAuxiliaryQuantity_;


    // Private member functions

        //- Compute n values of auxiliary fields from n + 1 moment fields
        void computeAuxiliaryFields();

        //- Updates reconstructed moments from the corresponding values of
        //  auxiliary quantities
        void updateMomentFieldsFromAuxiliaryQuantities
        (
            const surfaceScalarField& m0f,
            const PtrList<surfaceScalarField>& auxiliaryFieldsf,
            PtrList<surfaceScalarField>& mf
        );

        //- Compute n + 1 moments from n values of the auxiliary quantity
        void auxiliaryQuantitiesToMoments
        (
            const scalarList& auxiliaryQuantityf,
            scalarList& mf,
            scalar m0 = 1.0
        );

        //- Whether the flux leaves the cell through the face, and if so
        //  the patch and the face on it (-1 and the face itself for an
        //  internal face) and the side of the face the cell reconstructs
        bool outgoingFace
        (
            const label celli,
            const label facei,
            label& patchi,
            label& pFacei,
            bool& ownSide
        ) const;

        //- Add to mPlus the moments reconstructed on the cell's side of a
        //  face the flux leaves through, from the auxiliary quantities up
        //  to index p as limited so far and the upwind ones above it
        void addFaceMomentsToMPlus
        (
            const label p,
            const label patchi,
            const label facei,
            const bool ownSide,
            scalarList& mPlus
        );

        //- Count the faces with outgoing flux of every cell
        void countFacesWithOutgoingFlux() const;

        //- Reconstructs auxiliary fields
        void interpolateFields();

        //- Applies additional limitation to auxiliary fields, if needed
        void limitAuxiliaryFields();


public:

    //- Runtime type information
    TypeName("zeta");


    // Static member functions

        //- Compute nMoments moments from the nMoments - 1 values of zeta_k;
        //  public so that it can be tested without a mesh
        static void zetaToMoments
        (
            const scalarList& zetaf,
            scalarList& mf,
            const label nMoments,
            scalar m0 = 1.0
        );

        //- Compute nMoments moments from the nMoments - 1 canonical moments
        static void canonicalMomentsToMoments
        (
            const scalarList& canonicalMomentsf,
            scalarList& mf,
            const label nMoments,
            scalar m0 = 1.0
        );


    // Constructors

        //- Construct from univariateMomentSet
        zeta
        (
            const dictionary& dict,
            const scalarQuadratureApproximation& quadrature,
            const surfaceScalarField& phi,
            const supportType& support
        );


    //- Destructor
    virtual ~zeta();


    // Public member functions

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const;

        //- Update moment advection
        virtual void update();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace univariateAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
