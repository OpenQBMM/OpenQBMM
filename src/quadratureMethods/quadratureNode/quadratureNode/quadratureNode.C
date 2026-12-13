/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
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

\*---------------------------------------------------------------------------*/

#include "quadratureNode.H"

// * * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * //

template<class scalarType, class vectorType>
Foam::word Foam::quadratureNode<scalarType, vectorType>::nodeName
(
    const labelList& indexes,
    const labelList& nNodes
)
{
    label nNamed = indexes.size();

    if (nNodes.size() == indexes.size())
    {
        while (nNamed > 1 && nNodes[nNamed - 1] <= 1)
        {
            nNamed--;
        }
    }

    return
        "node"
      + mappedList<scalar>::listToWord
        (
            labelList(SubList<label>(indexes, nNamed))
        );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
template<class scalarType, class vectorType>
Foam::quadratureNode<scalarType, vectorType>::quadratureNode
(
    const word& name,
    const word& distributionName,
    const fvMesh& mesh,
    const dimensionSet& weightDimensions,
    const PtrList<dimensionSet>& abscissaeDimensions
)
:
    name_(IOobject::groupName(name, distributionName)),
    weight_
    (
        IOobject
        (
            IOobject::groupName("weight", name_),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensioned<typename weightType::value_type>
        (
            "zeroWeight",
            weightDimensions,
            pTraits<typename weightType::value_type>::zero
        )
    ),
    abscissae_(),
    scalarIndexes_(),
    velocityIndexes_(),
    sizeIndex_(-1),
    lengthBased_(false),
    massBased_(false),
    rhoPtr_(nullptr),
    useVolumeFraction_(false)
{
    if (weightDimensions == dimless)
    {
        useVolumeFraction_ = true;
    }

    forAll(abscissaeDimensions, dimi)
    {
        if (abscissaeDimensions[dimi] == dimVelocity)
        {
            velocityIndexes_.append(dimi);
        }
        else
        {
            scalarIndexes_.append(dimi);

            if
            (
                (abscissaeDimensions[dimi] == dimMass)
             || (abscissaeDimensions[dimi] == dimVolume)
             || (abscissaeDimensions[dimi] == dimLength)
            )
            {
                if (sizeIndex_ != -1)
                {
                    FatalErrorInFunction
                        << "Only one abscissa can be sized based."
                        << abort(FatalError);
                }

                sizeIndex_ = dimi;

                if (abscissaeDimensions[dimi] == dimLength)
                {
                    lengthBased_ = true;
                }
                else if (abscissaeDimensions[dimi] == dimMass)
                {
                    massBased_ = true;

                    // The density belongs to the distribution, not to the
                    // node, so it is the group of the name that selects it:
                    // the whole name carries the node as well
                    word rhoName =
                        IOobject::groupName
                        (
                            "thermo:rho",
                            IOobject::group(name_)
                        );

                    if (mesh.foundObject<volScalarField>(rhoName))
                    {
                        rhoPtr_ = &mesh.lookupObject<volScalarField>(rhoName);
                    }
                    else
                    {
                        WarningInFunction
                            << "Abscissa " << dimi << " of node " << name_
                            << " is a mass, but " << rhoName
                            << " was not found." << nl
                            << "    Its diameter and number density will be"
                            << " computed as if it were a volume." << endl;
                    }
                }
            }
        }
    }

    abscissae_.resize(scalarIndexes_.size());

    forAll(abscissae_, dimi)
    {
        label cmpt = scalarIndexes_[dimi];

        abscissae_.set
        (
            dimi,
            new abscissaType
            (
                IOobject
                (
                    IOobject::groupName("abscissa" + Foam::name(dimi), name_),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar
                (
                    "zeroAbscissa",
                    abscissaeDimensions[cmpt],
                    Zero
                )
            )
        );
    }
}


template<class scalarType, class vectorType>
Foam::quadratureNode<scalarType, vectorType>::quadratureNode
(
    const word& name,
    const word& distributionName,
    const fvMesh& mesh,
    const dimensionSet& weightDimensions,
    const PtrList<dimensionSet>& abscissaeDimensions,
    const wordList& boundaryTypes
)
:
    name_(IOobject::groupName(name, distributionName)),
    weight_
    (
        IOobject
        (
            IOobject::groupName("weight", name_),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensioned<typename weightType::value_type>
        (
            "zeroWeight",
            weightDimensions,
            pTraits<typename weightType::value_type>::zero
        ),
        boundaryTypes
    ),
    abscissae_(),
    scalarIndexes_(),
    velocityIndexes_(),
    sizeIndex_(-1),
    lengthBased_(false),
    massBased_(false),
    rhoPtr_(nullptr),
    useVolumeFraction_(false)
{
    if (weightDimensions == dimless)
    {
        useVolumeFraction_ = true;
    }

    forAll(abscissaeDimensions, dimi)
    {
        if (abscissaeDimensions[dimi] == dimVelocity)
        {
            velocityIndexes_.append(dimi);
        }
        else
        {
            scalarIndexes_.append(dimi);

            if
            (
                (abscissaeDimensions[dimi] == dimMass)
             || (abscissaeDimensions[dimi] == dimVolume)
             || (abscissaeDimensions[dimi] == dimLength)
            )
            {
                if (sizeIndex_ != -1)
                {
                    FatalErrorInFunction
                        << "Only one abscissae can be sized based."
                        << abort(FatalError);
                }

                sizeIndex_ = dimi;

                if (abscissaeDimensions[dimi] == dimLength)
                {
                    lengthBased_ = true;
                }
                else if (abscissaeDimensions[dimi] == dimMass)
                {
                    massBased_ = true;

                    word rhoName = 
                        IOobject::groupName
                        (
                            "thermo:rho", 
                            IOobject::group(name_)
                        );

                    if (mesh.foundObject<volScalarField>(rhoName))
                    {
                        rhoPtr_ = &mesh.lookupObject<volScalarField>(rhoName);
                    }
                    else
                    {
                        WarningInFunction
                            << "Abscissa " << dimi << " of node " << name_
                            << " is a mass, but " << rhoName
                            << " was not found." << nl
                            << "    Its diameter and number density will be"
                            << " computed as if it were a volume." << endl;
                    }
                }
            }
        }
    }

    abscissae_.resize(scalarIndexes_.size());

    forAll(abscissae_, dimi)
    {
        label cmpt = scalarIndexes_[dimi];

        abscissae_.set
        (
            dimi,
            new abscissaType
            (
                IOobject
                (
                    IOobject::groupName("abscissa" + Foam::name(dimi), name_),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar
                (
                    "zeroAbscissa",
                    abscissaeDimensions[cmpt],
                    Zero
                ),
                boundaryTypes
            )
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class scalarType, class vectorType>
Foam::quadratureNode<scalarType, vectorType>::~quadratureNode()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class scalarType, class vectorType>
Foam::autoPtr<Foam::quadratureNode<scalarType, vectorType>>
Foam::quadratureNode<scalarType, vectorType>::clone() const
{
    notImplemented("quadratureNode::clone() const");
    return nullptr;
}


template<class scalarType, class vectorType>
Foam::tmp<Foam::volScalarField>
Foam::quadratureNode<scalarType, vectorType>::d
(
    const volScalarField& abscissa
) const
{
    if (sizeIndex_ == -1)
    {
        return tmp<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    "d",
                    weight_.time().timeName(),
                    weight_.mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                weight_.mesh(),
                dimensionedScalar("d", dimLength, Zero)
            )
        );
    }

    if (lengthBased_)
    {
        return abscissa;
    }

    if (massBased_ && rhoPtr_)
    {
        return cbrt(abscissa*6.0/(Foam::constant::mathematical::pi*(*rhoPtr_)));
    }

    return cbrt(abscissa*6.0/Foam::constant::mathematical::pi);
}


template<class scalarType, class vectorType>
Foam::scalar Foam::quadratureNode<scalarType, vectorType>::d
(
    const label celli,
    const scalar& abscissa
) const
{
    if (sizeIndex_ == -1)
    {
        return 0.0;
    }

    if (lengthBased_)
    {
        return abscissa;
    }

    if (massBased_ && rhoPtr_)
    {
        return cbrt
        (
            abscissa*6.0/(Foam::constant::mathematical::pi*(*rhoPtr_)[celli])
        );
    }

    return cbrt(abscissa*6.0/Foam::constant::mathematical::pi);
}


template<class scalarType, class vectorType>
Foam::tmp<Foam::volScalarField>
Foam::quadratureNode<scalarType, vectorType>::particleVolume
(
    const volScalarField& abscissa
) const
{
    if (lengthBased_)
    {
        return Foam::constant::mathematical::pi/6.0*pow3(abscissa);
    }

    if (massBased_ && rhoPtr_)
    {
        return abscissa/(*rhoPtr_);
    }

    return abscissa;
}


template<class scalarType, class vectorType>
Foam::scalar Foam::quadratureNode<scalarType, vectorType>::particleVolume
(
    const label celli,
    const scalar& abscissa
) const
{
    if (lengthBased_)
    {
        return Foam::constant::mathematical::pi/6.0*pow3(abscissa);
    }

    if (massBased_ && rhoPtr_)
    {
        return abscissa/(*rhoPtr_)[celli];
    }

    return abscissa;
}


template<class scalarType, class vectorType>
Foam::tmp<Foam::volScalarField>
Foam::quadratureNode<scalarType, vectorType>::numberDensity
(
    const volScalarField& weight,
    const volScalarField& abscissa
) const
{
    if (!useVolumeFraction_)
    {
        return weight;
    }

    // The volume of an empty node is bounded below, as in the scalar form
    tmp<volScalarField> v(particleVolume(abscissa));

    return
        weight
       /max(v(), dimensionedScalar("vMin", v().dimensions(), pow3(SMALL)));
}


template<class scalarType, class vectorType>
Foam::scalar Foam::quadratureNode<scalarType, vectorType>::numberDensity
(
    const label celli,
    const scalar& weight,
    const scalar& abscissa
) const
{
    if (!useVolumeFraction_)
    {
        return weight;
    }

    return weight/max(pow3(SMALL), particleVolume(celli, abscissa));
}


template<class scalarType, class vectorType>
Foam::label Foam::quadratureNode<scalarType, vectorType>::shareOrder() const
{
    if (!useVolumeFraction_ || sizeIndex_ == -1)
    {
        return 0;
    }

    return lengthBased_ ? 3 : 1;
}


template<class scalarType, class vectorType>
Foam::scalar Foam::quadratureNode<scalarType, vectorType>::shareCoefficient
(
    const label celli
) const
{
    if (!useVolumeFraction_ || sizeIndex_ == -1)
    {
        return 1;
    }

    if (lengthBased_)
    {
        return Foam::constant::mathematical::pi/6.0;
    }

    if (massBased_ && rhoPtr_)
    {
        return 1.0/(*rhoPtr_)[celli];
    }

    return 1;
}


template<class scalarType, class vectorType>
Foam::scalar Foam::quadratureNode<scalarType, vectorType>::shareSize
(
    const scalar& abscissa
) const
{
    if (!useVolumeFraction_ || sizeIndex_ == -1)
    {
        return 1;
    }

    // Bounded below as the particle volume of numberDensity is
    if (lengthBased_)
    {
        return max(pow3(abscissa), pow3(SMALL));
    }

    return max(abscissa, pow3(SMALL));
}


template<class scalarType, class vectorType>
Foam::scalar Foam::quadratureNode<scalarType, vectorType>::dAbscissaDd
(
    const label celli,
    const scalar& d
) const
{
    if (lengthBased_)
    {
        return 1;
    }

    // dv/dd of a sphere, times the density for a mass
    const scalar dVdd = 0.5*Foam::constant::mathematical::pi*sqr(d);

    if (massBased_ && rhoPtr_)
    {
        return (*rhoPtr_)[celli]*dVdd;
    }

    return dVdd;
}


// ************************************************************************* //
