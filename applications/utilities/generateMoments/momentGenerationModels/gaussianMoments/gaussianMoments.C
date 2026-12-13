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

\*---------------------------------------------------------------------------*/

#include "gaussianMoments.H"
#include "constants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace momentGenerationSubModels
{
    defineTypeNameAndDebug(gaussian, 0);

    addToRunTimeSelectionTable
    (
        momentGenerationModel,
        gaussian,
        dictionary
    );
}
}


namespace
{

//- Values of a field on the cells (patchi = -1) or on a patch
template<class Type>
const Foam::Field<Type>& values
(
    const Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>& f,
    const Foam::label patchi
)
{
    if (patchi == -1)
    {
        return f.primitiveField();
    }

    return f.boundaryField()[patchi];
}

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::momentGenerationSubModels::gaussian::gaussian
(
    const fvMesh& mesh,
    const dictionary& dict,
    const word& phaseName,
    const labelListList& momentOrders,
    const label nNodes
)
:
    momentGenerationModel(mesh, dict, phaseName, momentOrders, nNodes),
    m0_
    (
        IOobject
        (
            IOobject::groupName("alpha", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            "m0",
            momentDimensions_(0),
            Zero
        )
    ),
    U_
    (
        IOobject
        (
            IOobject::groupName("U", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector::lookupOrDefault
        (
            "U",
            dict,
            dimVelocity,
            Zero
        )
    ),
    Theta_
    (
        IOobject
        (
            IOobject::groupName("Theta", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar::lookupOrDefault
        (
            "Theta",
            dict,
            sqr(dimVelocity),
            0
        )
    ),
    Sigma_
    (
        IOobject
        (
            IOobject::groupName("Sigma", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedSymmTensor::lookupOrDefault
        (
            "Sigma",
            dict,
            sqr(dimVelocity),
            Zero
        )
    ),
    phaseSigma_(dict.found("Sigma") || Sigma_.headerOk()),
    phaseTheta_(dict.found("Theta") || Theta_.headerOk()),
    maxOrders_(Zero)
{
    if (nDimensions_ > 3)
    {
        FatalErrorInFunction
            << "The moments of phase " << phaseName << " have "
            << nDimensions_ << " coordinates; a Gaussian of velocity has "
            << "one to three." << nl
            << exit(FatalError);
    }

    const labelList zeroOrder(nDimensions_, Zero);

    forAll(zeroOrder, cmpt)
    {
        labelList orderOne(zeroOrder);
        orderOne[cmpt] = 1;

        if
        (
            momentDimensions_(orderOne)/momentDimensions_(zeroOrder)
         != dimVelocity
        )
        {
            FatalErrorInFunction
                << "Coordinate " << cmpt << " of the moments of phase "
                << phaseName << " is not a velocity; a Gaussian of velocity "
                << "has velocities alone." << nl
                << exit(FatalError);
        }
    }

    forAll(momentOrders, mi)
    {
        forAll(momentOrders[mi], cmpt)
        {
            maxOrders_[cmpt] = max(maxOrders_[cmpt], momentOrders[mi][cmpt]);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::momentGenerationSubModels::gaussian::~gaussian()
{}


// * * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * //

Foam::tmp<Foam::symmTensorField>
Foam::momentGenerationSubModels::gaussian::covariance
(
    const dictionary& dict,
    const label size,
    const symmTensorField& phaseSigma,
    const scalarField& phaseTheta
) const
{
    tmp<symmTensorField> tSigma;

    if (dict.found("Sigma"))
    {
        tSigma = tmp<symmTensorField>::New("Sigma", dict, size);
    }
    else if (dict.found("Theta"))
    {
        tSigma = symmTensor::I*scalarField("Theta", dict, size);
    }
    else if (phaseSigma_)
    {
        tSigma = tmp<symmTensorField>::New(phaseSigma);
    }
    else if (phaseTheta_)
    {
        tSigma = symmTensor::I*phaseTheta;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Neither Sigma nor Theta given for the moments of phase "
            << m0_.group() << ", in " << dict.name() << " or for the phase."
            << nl
            << exit(FatalIOError);
    }

    const symmTensorField& Sigma = tSigma();

    // The variances, on the diagonal, are not negative
    forAll(Sigma, pointi)
    {
        const tensor S(Sigma[pointi]);

        for (label j = 0; j < nDimensions_; j++)
        {
            if (S(j, j) < 0)
            {
                FatalIOErrorInFunction(dict)
                    << "Negative variance " << S(j, j)
                    << " of velocity component " << j
                    << " in the moments of phase " << m0_.group() << nl
                    << exit(FatalIOError);
            }
        }
    }

    return tSigma;
}


void Foam::momentGenerationSubModels::gaussian::setMoments
(
    const scalarField& m0,
    const vectorField& U,
    const symmTensorField& Sigma
)
{
    // The moments of unit mass of a point up to the highest orders, stored
    // by the index k0 n1 n2 + k1 n2 + k2; the moments the recursion takes
    // for k come before k in this order
    const label n1 = maxOrders_[1] + 1;
    const label n2 = maxOrders_[2] + 1;

    scalarList M((maxOrders_[0] + 1)*n1*n2);

    auto index = [n1, n2](const FixedList<label, 3>& k)
    {
        return (k[0]*n1 + k[1])*n2 + k[2];
    };

    forAll(m0, pointi)
    {
        const vector& Up = U[pointi];
        const tensor S(Sigma[pointi]);

        M[0] = 1;

        for (label m = 1; m < M.size(); m++)
        {
            const FixedList<label, 3> k({m/(n1*n2), (m/n2) % n1, m % n2});

            // M_k = U_i M_k' + sum_j Sigma_ij k'_j M_(k' - e_j), with
            // k' = k - e_i for the last component i of non-zero order
            const direction i = (k[2] ? 2 : (k[1] ? 1 : 0));

            FixedList<label, 3> kPrev(k);
            kPrev[i]--;

            scalar Mk = Up[i]*M[index(kPrev)];

            for (direction j = 0; j < 3; j++)
            {
                if (kPrev[j] > 0)
                {
                    FixedList<label, 3> kPrev2(kPrev);
                    kPrev2[j]--;

                    Mk += S(i, j)*kPrev[j]*M[index(kPrev2)];
                }
            }

            M[m] = Mk;
        }

        forAll(moments_, mi)
        {
            FixedList<label, 3> k(Zero);

            forAll(momentOrders_[mi], cmpt)
            {
                k[cmpt] = momentOrders_[mi][cmpt];
            }

            moments_[mi][pointi] = m0[pointi]*M[index(k)];
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::momentGenerationSubModels::gaussian::updateMoments
(
    const dictionary& dict,
    const label patchi
)
{
    const label size = reset(patchi);

    const scalarField m0
    (
        dict.found("m0")
      ? scalarField("m0", dict, size)
      : values(m0_, patchi)
    );

    const vectorField U
    (
        dict.found("U")
      ? vectorField("U", dict, size)
      : values(U_, patchi)
    );

    const symmTensorField Sigma
    (
        covariance(dict, size, values(Sigma_, patchi), values(Theta_, patchi))
    );

    setMoments(m0, U, Sigma);
}


void Foam::momentGenerationSubModels::gaussian::updateMoments
(
    const dictionary& dict,
    const labelList& cells
)
{
    const label size = reset(cells);

    const scalarField m0
    (
        dict.found("m0")
      ? scalarField("m0", dict, size)
      : scalarField(m0_.primitiveField(), cells)
    );

    const vectorField U
    (
        dict.found("U")
      ? vectorField("U", dict, size)
      : vectorField(U_.primitiveField(), cells)
    );

    const symmTensorField Sigma
    (
        covariance
        (
            dict,
            size,
            symmTensorField(Sigma_.primitiveField(), cells),
            scalarField(Theta_.primitiveField(), cells)
        )
    );

    setMoments(m0, U, Sigma);
}

// ************************************************************************* //
