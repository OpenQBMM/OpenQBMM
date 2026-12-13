/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2026 Alberto Passalacqua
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
    Foam::momentGenerationSubModels::gaussian

Description
    Generates the moments of a Gaussian distribution of velocity of
    zero-order moment \f$ m_0 \f$, mean \f$ \mathbf{U} \f$ and covariance
    \f$ \Sigma \f$,

    \f[
        M_{\mathbf{k}} = m_0 \int \prod_{j=1}^{d} v_j^{k_j}
        \mathcal{N}(\mathbf{v}; \mathbf{U}, \Sigma) \, d\mathbf{v}
    \f]

    in the d = 1, 2 or 3 velocity components that are the coordinates of the
    moment set. The moments are exact, computed by the recursion that
    integration by parts gives,

    \f[
        M_{\mathbf{k} + \mathbf{e}_i} = U_i M_{\mathbf{k}}
          + \sum_{j=1}^{d} \Sigma_{ij} k_j M_{\mathbf{k} - \mathbf{e}_j},
        \qquad
        M_{\mathbf{0}} = m_0
    \f]

    which holds for a singular covariance too: \f$ \Sigma = 0 \f$ gives the
    moments of particles all at \f$ \mathbf{U} \f$.

    The covariance is Sigma, or \f$ \Theta \mathbf{I} \f$ for an isotropic
    distribution of granular temperature Theta. The internal field (the
    dictionary internal or default), each patch and each region take m0, U,
    and Sigma or Theta from their dictionary; what it does not give, from
    the fields alpha.<phase>, U.<phase>, Sigma.<phase> or Theta.<phase> of
    the start time, or from the entries U, Sigma and Theta of the phase.
    Sigma is taken over Theta given at the same level, and either given in
    a dictionary over both of the phase. Without a field, m0 is zero and U
    is zero.

Usage
    \verbatim
    particles
    {
        type                gaussian;
        weightDimension     [0 0 0 0 0 0 0];
        abscissaDimension   [0 1 -1 0 0 0 0];

        Theta               1;

        default
        {
            m0      uniform 0.1;
            U       uniform (0 0 0);
        }

        regions
        (
            boxToCell
            {
                box     (0 -1 -1) (0.5 1 1);
                m0      uniform 0.3;
                Sigma   uniform (1 0.2 0 0.5 0 0.5);
            }
        );
    }
    \endverbatim

SourceFiles
    gaussianMoments.C

\*---------------------------------------------------------------------------*/

#ifndef gaussian_H
#define gaussian_H

#include "momentGenerationModel.H"
#include "volFields.H"
#include "FixedList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{

/*---------------------------------------------------------------------------*\
                        Class gaussian Declaration
\*---------------------------------------------------------------------------*/

class gaussian
:
    public momentGenerationModel
{
protected:
    // Protected data

        //- Zero order moment
        volScalarField m0_;

        //- Mean velocity field
        volVectorField U_;

        //- Isotropic variance
        volScalarField Theta_;

        //- Full covariance tensor
        volSymmTensorField Sigma_;

        //- Whether the phase gives Sigma, as a field or an entry
        bool phaseSigma_;

        //- Whether the phase gives Theta, as a field or an entry
        bool phaseTheta_;

        //- Highest order of each velocity component in the moment set,
        //  zero for the components beyond the dimensions of the set
        FixedList<label, 3> maxOrders_;


    // Protected member functions

        //- Covariance at the points of a dictionary: Sigma or Theta of the
        //  dictionary, otherwise of the phase at the same points
        tmp<symmTensorField> covariance
        (
            const dictionary& dict,
            const label size,
            const symmTensorField& phaseSigma,
            const scalarField& phaseTheta
        ) const;

        //- Set the moments from m0, U and the covariance at each point
        void setMoments
        (
            const scalarField& m0,
            const vectorField& U,
            const symmTensorField& Sigma
        );


public:

        //- Runtime type information
        TypeName("gaussian");


    // Constructors

        //- Construct from components
        gaussian
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const word& phaseName,
            const labelListList& momentOrders,
            const label nNodes
        );


    //- Destructor
    virtual ~gaussian();


    // Public member functions

        //- Update the moments from a dictionary, on the cells
        //  (patchi = -1) or on a patch
        virtual void updateMoments
        (
            const dictionary& dict,
            const label patchi = -1
        );

        //- Update the moments from a dictionary, on a set of cells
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
