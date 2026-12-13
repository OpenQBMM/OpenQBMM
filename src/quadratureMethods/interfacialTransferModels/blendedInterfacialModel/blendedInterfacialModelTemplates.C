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

\*---------------------------------------------------------------------------*/

#include "blendedInterfacialModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class modelType>
Foam::interfacialTransfer::blendedInterfacialModel<modelType>::
blendedInterfacialModel
(
    const dictionary& phaseProperties,
    const word& force,
    const wordList& phaseNames
)
:
    phase1Name_(phaseNames[0]),
    phase2Name_(phaseNames[1]),
    blending_(),
    model_(),
    model1In2_(),
    model2In1_()
{
    const HashTable<dictionary> models(readPairDicts(phaseProperties, force));

    const word key(pairKey(phase1Name_, "and", phase2Name_));
    const word key1In2(pairKey(phase1Name_, "in", phase2Name_));
    const word key2In1(pairKey(phase2Name_, "in", phase1Name_));

    if (models.found(key))
    {
        model_ =
            modelType::New
            (
                models[key],
                pairInfo(phaseProperties, phase1Name_, "and", phase2Name_)
            );
    }

    if (models.found(key1In2))
    {
        model1In2_ =
            modelType::New
            (
                models[key1In2],
                pairInfo(phaseProperties, phase1Name_, "in", phase2Name_)
            );
    }

    if (models.found(key2In1))
    {
        model2In1_ =
            modelType::New
            (
                models[key2In1],
                pairInfo(phaseProperties, phase2Name_, "in", phase1Name_)
            );
    }

    const dictionary& blendingDicts = phaseProperties.subDict("blending");

    blending_ =
        blendingMethod::New
        (
            blendingDicts.found(force)
          ? blendingDicts.subDict(force)
          : blendingDicts.subDict("default"),
            phaseNames
        );
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class modelType>
Foam::interfacialTransfer::blendedInterfacialModel<modelType>::
~blendedInterfacialModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class modelType>
template<class Evaluate>
Foam::tmp<typename modelType::fieldType>
Foam::interfacialTransfer::blendedInterfacialModel<modelType>::blend
(
    const phaseState& phase1,
    const phaseState& phase2,
    const Evaluate& evaluate
) const
{
    typedef typename modelType::fieldType fieldType;

    tmp<fieldType> tK
    (
        fieldType::New
        (
            modelType::typeName + ":K",
            phase1.mesh(),
            dimensioned<typename fieldType::value_type>(modelType::dimK, Zero)
        )
    );

    if (!active())
    {
        return tK;
    }

    fieldType& K = tK.ref();

    tmp<volScalarField> f1;
    tmp<volScalarField> f2;

    if (model_.valid() || model1In2_.valid())
    {
        f1 = blending_->f1(phase1, phase2);
    }

    if (model_.valid() || model2In1_.valid())
    {
        f2 = blending_->f2(phase1, phase2);
    }

    if (model_.valid())
    {
        K += evaluate(model_(), orderedPair(phase1, phase2))*(f1() - f2());
    }

    if (model1In2_.valid())
    {
        K += evaluate(model1In2_(), orderedPair(phase1, phase2))*(1 - f1());
    }

    if (model2In1_.valid())
    {
        // The model of phase 2 dispersed gives the force on phase 2, and
        // the node of phase 1 receives its opposite; a scalar coefficient
        // is the same seen from either side
        const scalar sign =
            pTraits<typename fieldType::value_type>::rank > 0 ? -1 : 1;

        K += sign*evaluate(model2In1_(), orderedPair(phase2, phase1))*f2();
    }

    return tK;
}


template<class modelType>
Foam::tmp<typename modelType::fieldType>
Foam::interfacialTransfer::blendedInterfacialModel<modelType>::K
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    return blend
    (
        phase1,
        phase2,
        [](const modelType& model, const orderedPair& pair)
        {
            return model.K(pair);
        }
    );
}


template<class modelType>
template<class Arg, class... Args>
Foam::tmp<typename modelType::fieldType>
Foam::interfacialTransfer::blendedInterfacialModel<modelType>::K
(
    const phaseState& phase1,
    const phaseState& phase2,
    const Arg& arg,
    const Args&... args
) const
{
    return blend
    (
        phase1,
        phase2,
        [&](const modelType& model, const orderedPair& pair)
        {
            return model.K(pair, arg, args...);
        }
    );
}


// ************************************************************************* //
