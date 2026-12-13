/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2016 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

Description
    The turbulence models of the continuous phase: the phase-compressible
    models of OpenFOAM instantiated on continuousPhase as their transport
    model. Their run-time selection tables belong to that instantiation, so
    they do not share a name with the tables of the multiphase solvers of
    OpenFOAM, which libraries loaded at run time may bring in.

    The laminar model and the RAS and LES models of OpenFOAM that are
    written for any transport model are compiled: RAS kEpsilon,
    realizableKE, RNGkEpsilon, kOmega and kOmegaSST, the Reynolds stress
    models LRR and SSG (below), LES Smagorinsky, WALE,
    kEqn and dynamicKEqn. They are the turbulence of the liquid alone:
    the models of OpenFOAM for bubbly flows (kOmegaSSTSato, LaheyKEpsilon,
    mixtureKEpsilon, SmagorinskyZhang, NicenoKEqn) take the gas from the
    two-phase system of OpenFOAM, which the bubbles of the solver are not,
    and are not compiled.

\*---------------------------------------------------------------------------*/

#include "PhaseCompressibleTurbulenceModel.H"
#include "continuousPhase.H"
#include "addToRunTimeSelectionTable.H"
#include "makeTurbulenceModel.H"

#include "ThermalDiffusivity.H"
#include "EddyDiffusivity.H"

#include "laminarModel.H"
#include "RASModel.H"
#include "LESModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makeTurbulenceModelTypes
(
    volScalarField,
    volScalarField,
    compressibleTurbulenceModel,
    PhaseCompressibleTurbulenceModel,
    ThermalDiffusivity,
    continuousPhase
);

makeBaseTurbulenceModel
(
    volScalarField,
    volScalarField,
    compressibleTurbulenceModel,
    PhaseCompressibleTurbulenceModel,
    ThermalDiffusivity,
    continuousPhase
);

#define makeLaminarModel(Type)                                                 \
    makeTemplatedLaminarModel                                                  \
    (continuousPhasePhaseCompressibleTurbulenceModel, laminar, Type)

#define makeRASModel(Type)                                                     \
    makeTemplatedTurbulenceModel                                               \
    (continuousPhasePhaseCompressibleTurbulenceModel, RAS, Type)

#define makeLESModel(Type)                                                     \
    makeTemplatedTurbulenceModel                                               \
    (continuousPhasePhaseCompressibleTurbulenceModel, LES, Type)

// * * * * * * * * * * * * * * * Laminar models  * * * * * * * * * * * * * * //

#include "Stokes.H"
makeLaminarModel(Stokes);

// * * * * * * * * * * * * * * * * RAS models  * * * * * * * * * * * * * * * //

#include "kEpsilon.H"
makeRASModel(kEpsilon);

#include "realizableKE.H"
makeRASModel(realizableKE);

#include "RNGkEpsilon.H"
makeRASModel(RNGkEpsilon);

#include "kOmega.H"
makeRASModel(kOmega);

#include "kOmegaSST.H"
makeRASModel(kOmegaSST);

// The Reynolds stress models. On a phase they need their k and epsilon
// fields named with the phase, as the other models name theirs; LRR.C and
// SSG.C of OpenFOAM v2606 read "k" and "epsilon", which the patch
// doc/openfoam-v2606-rsm-grouped-fields.patch corrects. EBRSM is not
// compiled: it resolves the wall, with its stresses fixed at zero there,
// and the meshes of the liquid carry wall functions.
#include "LRR.H"
makeRASModel(LRR);

#include "SSG.H"
makeRASModel(SSG);

// * * * * * * * * * * * * * * * * LES models  * * * * * * * * * * * * * * * //

#include "Smagorinsky.H"
makeLESModel(Smagorinsky);

#include "WALE.H"
makeLESModel(WALE);

#include "kEqn.H"
makeLESModel(kEqn);

#include "dynamicKEqn.H"
makeLESModel(dynamicKEqn);


// ************************************************************************* //
