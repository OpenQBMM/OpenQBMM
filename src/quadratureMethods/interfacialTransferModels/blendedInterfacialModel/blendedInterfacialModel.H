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
    Foam::interfacialTransfer::blendedInterfacialModel

Description
    The models of one interfacial transfer between two phases, blended by
    their volume fractions.

    The models are read from the list of the phase properties named after
    the transfer, with one entry for each role a pair of phases can have:
    phase 1 dispersed in phase 2, phase 2 dispersed in phase 1, and the two
    continuous. An absent entry contributes nothing. The models are blended
    by the method of the sub-dictionary of blending named after the
    transfer, or its default one:

    \f[
        K = K_{1\,and\,2} (f_1 - f_2) + K_{1\,in\,2} (1 - f_1)
          + K_{2\,in\,1} f_2
    \f]

    with phase 1 and phase 2 in the order of the list of phases. The result
    is the coefficient, or the force, of a node of phase 1 in the phase 2
    around it. In the model of phase 2 dispersed, the whole of phase 2,
    with the diameter the caller gives it, is the dispersed side, shared
    among the nodes of phase 1; its force enters with its sign reversed.

Usage
    \verbatim
    drag
    (
        (air in water)
        {
            type            SchillerNaumann;
            residualRe      1e-3;
            swarmCorrection { type none; }
        }

        (water in air)
        {
            ...
        }

        (air and water)
        {
            type            segregated;
            ...
        }
    );

    blending
    {
        default
        {
            type            linear;
            ...
        }
    }
    \endverbatim

SourceFiles
    blendedInterfacialModelTemplates.C
    pairDicts.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferBlendedInterfacialModel_H
#define interfacialTransferBlendedInterfacialModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "blendingMethod.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

//- The dictionaries of a list of pairs of phases, keyed by pairKey
HashTable<dictionary> readPairDicts
(
    const dictionary& dict,
    const word& keyword
);

//- The key of a pair of phases: "1 in 2" for phase 1 dispersed in phase
//  2, and "1 and 2" for the two continuous, with the two names in
//  alphabetical order
word pairKey(const word& phase1, const word& relation, const word& phase2);


/*---------------------------------------------------------------------------*\
                   Class blendedInterfacialModel Declaration
\*---------------------------------------------------------------------------*/

template<class modelType>
class blendedInterfacialModel
{
    // Private data

        //- Name of phase 1
        const word phase1Name_;

        //- Name of phase 2
        const word phase2Name_;

        //- The blending method
        autoPtr<blendingMethod> blending_;

        //- The model of the two phases continuous
        autoPtr<modelType> model_;

        //- The model of phase 1 dispersed in phase 2
        autoPtr<modelType> model1In2_;

        //- The model of phase 2 dispersed in phase 1
        autoPtr<modelType> model2In1_;


public:

    // Constructors

        //- Construct from the phase properties, the name of the force and
        //  the names of the two phases, in the order of the list of phases
        blendedInterfacialModel
        (
            const dictionary& phaseProperties,
            const word& force,
            const wordList& phaseNames
        );


    //- Destructor
    ~blendedInterfacialModel();


    // Member Functions

        //- Whether any model of the force is given
        bool active() const
        {
            return model_.valid() || model1In2_.valid() || model2In1_.valid();
        }

        //- Whether a model of phase 1 dispersed in phase 2 is given
        bool phase1Dispersed() const
        {
            return model1In2_.valid();
        }

        //- Whether a model of phase 2 dispersed in phase 1 is given, which
        //  needs the diameter of phase 2
        bool phase2Dispersed() const
        {
            return model2In1_.valid();
        }

        //- Whether a model of the two phases continuous is given
        bool continuousGiven() const
        {
            return model_.valid();
        }

        //- The model of phase 1 dispersed in phase 2, for a quantity the
        //  caller weights by share1In2 itself, as the pseudo-turbulence or
        //  the fluid-mediated stress
        const modelType& model1In2() const
        {
            return model1In2_();
        }

        //- The share of the blend of the model of phase 1 dispersed in
        //  phase 2, 1 - f1
        tmp<volScalarField> share1In2
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const
        {
            return 1 - blending_->f1(phase1, phase2);
        }

        //- The model of phase 2 dispersed in phase 1
        const modelType& model2In1() const
        {
            return model2In1_();
        }

        //- The model of the two phases continuous
        const modelType& continuousModel() const
        {
            return model_();
        }

        //- The share of the blend of the model of phase 2 dispersed in
        //  phase 1, f2
        tmp<volScalarField> share2In1
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const
        {
            return blending_->f2(phase1, phase2);
        }

        //- The share of the blend of the model of the two phases
        //  continuous, f1 - f2
        tmp<volScalarField> shareContinuous
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const
        {
            return
                blending_->f1(phase1, phase2)
              - blending_->f2(phase1, phase2);
        }

        //- The coefficient, or the force, of a node of phase 1 in the phase
        //  2 around it
        tmp<typename modelType::fieldType> K
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const;

        //- The same, for models that take arguments after the pair, as the
        //  solubility and the enhancement of the mass transfer
        template<class Arg, class... Args>
        tmp<typename modelType::fieldType> K
        (
            const phaseState& phase1,
            const phaseState& phase2,
            const Arg& arg,
            const Args&... args
        ) const;

        //- Whether any of the models given satisfies a predicate
        template<class Predicate>
        bool anyModel(const Predicate& predicate) const
        {
            return
                (model_.valid() && predicate(model_()))
             || (model1In2_.valid() && predicate(model1In2_()))
             || (model2In1_.valid() && predicate(model2In1_()));
        }


private:

    // Private Member Functions

        //- The blend of the models, each evaluated on its ordered pair by
        //  the function given
        template<class Evaluate>
        tmp<typename modelType::fieldType> blend
        (
            const phaseState& phase1,
            const phaseState& phase2,
            const Evaluate& evaluate
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "blendedInterfacialModelTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
