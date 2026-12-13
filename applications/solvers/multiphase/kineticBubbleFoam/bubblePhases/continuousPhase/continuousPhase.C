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

#include "continuousPhase.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "ThermalDiffusivity.H"
#include "fvcDdt.H"
#include "fvmDdt.H"
#include "fvcLaplacian.H"
#include "fvmDiv.H"
#include "fvmSup.H"
#include "fvmLaplacian.H"
#include "uniformDimensionedFields.H"
#include "rhoReactionThermo.H"
#include "BasicChemistryModel.H"

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

namespace
{
    //- Store an old time of every field of the type in the registry but
    //  those named, so that each keeps the value of the start of every step
    template<class FieldType>
    void keepOldTimes
    (
        const Foam::objectRegistry& db,
        const Foam::wordHashSet& except
    )
    {
        for (const Foam::word& name : db.sortedNames<FieldType>())
        {
            // An old time is itself registered, as <name>_0
            if (!except.found(name) && !name.ends_with("_0"))
            {
                db.lookupObject<FieldType>(name).oldTime();
            }
        }
    }


    //- The thermo of a phase: a rhoReactionThermo where its mixture has
    //  species, a rhoThermo otherwise
    Foam::autoPtr<Foam::rhoThermo> newThermo
    (
        const Foam::fvMesh& mesh,
        const Foam::word& phaseName
    )
    {
        using namespace Foam;

        const IOdictionary thermoDict
        (
            IOobject
            (
                IOobject::groupName(basicThermo::dictName, phaseName),
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        const word mixture
        (
            thermoDict.subDict("thermoType").get<word>("mixture")
        );

        if (mixture != "pureMixture")
        {
            return autoPtr<rhoThermo>
            (
                rhoReactionThermo::New(mesh, phaseName).ptr()
            );
        }

        return rhoThermo::New(mesh, phaseName);
    }

    //- Whether the mass of the phase is written in the time directory, as
    //  a restart has it
    bool alphaRhoHeaderOk
    (
        const Foam::fvMesh& mesh,
        const Foam::word& phaseName
    )
    {
        return Foam::IOobject
        (
            Foam::IOobject::groupName("alphaRho", phaseName),
            mesh.time().timeName(),
            mesh,
            Foam::IOobject::NO_READ
        ).typeHeaderOk<Foam::volScalarField>(true);
    }
}
#include "fvcFlux.H"
#include "fvcDiv.H"
#include "fvcGrad.H"
#include "surfaceInterpolate.H"
#include "upwind.H"
#include "fixedValueFvsPatchFields.H"
#include "advectiveFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::continuousPhase::continuousPhase
(
    const fvMesh& mesh,
    const dictionary& phaseProperties,
    const word& phaseName
)
:
    volScalarField
    (
        IOobject
        (
            IOobject::groupName("alpha", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("alpha", dimless, 1)
    ),
    name_(phaseName),
    dict_(phaseProperties.subDict(phaseName)),
    residualAlpha_("residualAlpha", dimless, dict_),
    alphaScheme_(dict_.getOrDefault<word>("alphaScheme", "upwind")),
    thermo_(newThermo(mesh, phaseName)),
    U_
    (
        IOobject
        (
            IOobject::groupName("U", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    phiPtr_(),
    alphaPhi_
    (
        IOobject
        (
            IOobject::groupName("alphaPhi", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("alphaPhi", dimVolume/dimTime, 0)
    ),
    alphaRhoPhi_
    (
        IOobject
        (
            IOobject::groupName("alphaRhoPhi", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("alphaRhoPhi", dimMass/dimTime, 0)
    ),
    phiOwnPtr_(),
    phiNeiPtr_(),
    alphaRhoPhiOwn_
    (
        IOobject
        (
            IOobject::groupName("alphaRhoPhiOwn", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("alphaRhoPhiOwn", dimMass/dimTime, 0)
    ),
    alphaRhoPhiNei_
    (
        IOobject
        (
            IOobject::groupName("alphaRhoPhiNei", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("alphaRhoPhiNei", dimMass/dimTime, 0)
    ),
    alphaRho_
    (
        IOobject
        (
            IOobject::groupName("alphaRho", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        (*this)*thermo_->rho()
    ),
    alphaRhoSet_(alphaRhoHeaderOk(mesh, phaseName)),
    nClipped_(0),
    largestOverfill_(0),
    K_
    (
        IOobject
        (
            IOobject::groupName("K", phaseName),
            mesh.time().timeName(),
            mesh
        ),
        0.5*magSqr(U_)
    ),
    composition_(nullptr),
    inertIndex_(-1),
    Sc_(0),
    Sct_(dict_.getOrDefault<scalar>("Sct", 0.7)),
    maxMassIter_(dict_.getOrDefault<label>("maxMassIter", 50)),
    chemistry_(),
    // Under the name of the phase's fraction, unregistered, so that the
    // terms the model builds keep the names the cases give their schemes
    alphaTurbulence_
    (
        IOobject
        (
            IOobject::groupName("alpha", phaseName),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        Foam::max(*this, residualAlpha_)
    ),
    turbulence_()
{
    // The energy equation, the latent heats and the heats of the reactions
    // are written for the sensible forms of the energy
    if (thermo_->he().member() != "h" && thermo_->he().member() != "e")
    {
        FatalErrorInFunction
            << "The thermo of " << name_ << " carries "
            << thermo_->he().name() << "." << nl
            << "    Set energy sensibleEnthalpy or sensibleInternalEnergy in "
            << "constant/thermophysicalProperties." << name_ << "." << nl
            << exit(FatalError);
    }

    // The species of a solution, its solvent the inert species
    if (isA<rhoReactionThermo>(thermo_()))
    {
        composition_ = &refCast<rhoReactionThermo>(thermo_()).composition();

        const word inertSpecie(thermo_->get<word>("inertSpecie"));

        inertIndex_ = composition_->species().find(inertSpecie);

        if (inertIndex_ == -1)
        {
            FatalIOErrorInFunction(thermo_())
                << "The inert species " << inertSpecie << " of phase "
                << name_ << " is not one of its species, "
                << composition_->species() << "." << nl
                << exit(FatalIOError);
        }

        Sc_ = dict_.get<scalar>("Sc");

        // The chemistry of the solution, where the case has it
        IOobject chemistryIO
        (
            IOobject::groupName("chemistryProperties", phaseName),
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        );

        if (chemistryIO.typeHeaderOk<IOdictionary>(true))
        {
            chemistry_.reset
            (
                basicChemistryModel::New
                <
                    BasicChemistryModel<rhoReactionThermo>
                >
                (
                    refCast<rhoReactionThermo>(thermo_())
                ).ptr()
            );
        }
    }

    thermo_->validate("continuousPhase " + name_, "h", "e");

    // A condition of the velocity the pressure does not assign fixes the
    // flux of the phase through its patch to the flux of its value
    // (fixesFlux). An advective condition, or one derived from it, takes
    // that value from the one of the step before, carried at the speed of
    // the flux it gives itself: the flux does not answer the pressure, and
    // from rest it stays nil
    forAll(U_.boundaryField(), patchi)
    {
        const fvPatchVectorField& Up = U_.boundaryField()[patchi];

        if (isA<advectiveFvPatchVectorField>(Up))
        {
            FatalErrorInFunction
                << "The velocity " << U_.name() << " has the condition "
                << Up.type() << " on patch " << Up.patch().name()
                << ", which the pressure does not assign: the flux of "
                << name_ << " there is the flux of that velocity, which the "
                << "condition carries from the step before at the speed of "
                << "the flux itself, and which does not answer the pressure."
                << nl
                << "    Give the patch, in " << U_.objectRelPath()
                << ", a condition the pressure assigns where " << name_
                << " leaves through it, as inletOutlet or "
                << "pressureInletOutletVelocity, or one that gives the "
                << "velocity, as fixedValue." << nl
                << exit(FatalError);
        }
    }

    const word phiName(IOobject::groupName("phi", name_));

    IOobject phiHeader
    (
        phiName,
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    if (phiHeader.typeHeaderOk<surfaceScalarField>(true))
    {
        Info<< "Reading face flux field " << phiName << endl;

        phiPtr_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    phiName,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );
    }
    else
    {
        Info<< "Calculating face flux field " << phiName << endl;

        // The flux is fixed where the velocity is, so that the pressure
        // equation sees the boundaries the velocity sets
        wordList phiTypes
        (
            U_.boundaryField().size(),
            calculatedFvPatchScalarField::typeName
        );

        forAll(U_.boundaryField(), patchi)
        {
            if (fixesFlux(patchi))
            {
                phiTypes[patchi] = fixedValueFvsPatchScalarField::typeName;
            }
        }

        phiPtr_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    phiName,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                fvc::flux(U_),
                phiTypes
            )
        );
    }

    // The two streams of the liquid, read on a restart and the flux of
    // the velocity otherwise
    for (const word& name : {word("phiOwn"), word("phiNei")})
    {
        autoPtr<surfaceScalarField>& ptr =
            name == "phiOwn" ? phiOwnPtr_ : phiNeiPtr_;

        ptr.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName(name, phaseName),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                phiPtr_()
            )
        );
    }

    correctFluxes();

    // The volume fraction, the density, the flux and the velocity of the
    // phase have a value at the start of every step, the first included:
    // the rates of change the pressure equation of a solver takes, and the
    // velocity of the start of the step rebuilt from the flux
    this->oldTime();
    thermo_->rho().oldTime();
    phiPtr_().oldTime();
    U_.oldTime();
    K_.oldTime();
    alphaRho_.oldTime();

    // The energy and the species: the face fluxes of their matrices, for
    // the balance of every cell, and their values of the start of the
    // step from the first step on, the solvent's included
    mesh.setFluxRequired(thermo_->he().name());
    thermo_->he().oldTime();

    if (composition_)
    {
        for (const volScalarField& Y : composition_->Y())
        {
            mesh.setFluxRequired(Y.name());
            Y.oldTime();
        }
    }

    // The pressure of the start of the step, for the rate of its change the
    // energy of the phase takes, the first step included
    thermo_->p().oldTime();

    // The fraction the turbulence model sees, of the start of the step for
    // the rates of change of its equations, the first step included: it is
    // refreshed after every transport, before the model first asks for its
    // old time
    alphaTurbulence_.oldTime();

    // The fields the turbulence model registers, those it transports
    // (k, epsilon, omega, R, ...) among them, keep their values of the
    // start of the step from their construction, the first step included
    const wordHashSet registeredBefore(mesh.thisDb().toc());

    turbulence_ =
        PhaseCompressibleTurbulenceModel<continuousPhase>::New
        (
            alphaTurbulence_,
            thermo_->rho(),
            U_,
            alphaRhoPhi_,
            phiPtr_(),
            *this
        );

    keepOldTimes<volScalarField>(mesh.thisDb(), registeredBefore);
    keepOldTimes<volVectorField>(mesh.thisDb(), registeredBefore);
    keepOldTimes<volSymmTensorField>(mesh.thisDb(), registeredBefore);
    keepOldTimes<volTensorField>(mesh.thisDb(), registeredBefore);

    // The eddy viscosity from the fields of the model, as a solver of
    // OpenFOAM computes it before its first step, rather than the one read
    turbulence_->validate();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::continuousPhase::~continuousPhase()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::PhaseCompressibleTurbulenceModel<Foam::continuousPhase>&
Foam::continuousPhase::turbulence() const
{
    return turbulence_();
}


Foam::PhaseCompressibleTurbulenceModel<Foam::continuousPhase>&
Foam::continuousPhase::turbulence()
{
    return turbulence_();
}


bool Foam::continuousPhase::fixesFlux(const label patchi) const
{
    // A condition the pressure equation cannot assign a velocity to sets
    // the velocity, and with it the flux, itself
    return !U_.boundaryField()[patchi].assignable();
}


Foam::tmp<Foam::surfaceScalarField> Foam::continuousPhase::faceValue
(
    const surfaceScalarField& flux,
    const volScalarField& f
) const
{
    IStringStream scheme(alphaScheme_);

    return fvc::scheme<scalar>(flux, scheme)().interpolate(f);
}


void Foam::continuousPhase::correctBoundary
(
    volScalarField& alpha,
    const volScalarField& dispersedAlpha
) const
{
    const surfaceScalarField& phi = phiPtr_();

    forAll(alpha.boundaryFieldRef(), patchi)
    {
        fvPatchScalarField& alphap = alpha.boundaryFieldRef()[patchi];

        if (alphap.coupled())
        {
            continue;
        }

        // Within [0, 1] as the field is: the boundary value of the gas
        // exceeds one by round-off on an outflow patch, and the mass flux
        // of a negative fraction there would carry liquid in
        alphap ==
            Foam::max
            (
                Foam::min
                (
                    scalar(1) - dispersedAlpha.boundaryField()[patchi],
                    scalar(1)
                ),
                scalar(0)
            );

        if
        (
            !fixesFlux(patchi)
         && dispersedInflow_.size() == alpha.boundaryField().size()
         && dispersedInflow_[patchi]
        )
        {
            const scalarField& phip = phi.boundaryField()[patchi];

            forAll(alphap, facei)
            {
                if (phip[facei] < 0)
                {
                    alphap[facei] = 0;
                }
            }
        }
    }

    // The faces between processors see the cells across them
    alpha.correctBoundaryConditions();
}


void Foam::continuousPhase::setAlpha(const volScalarField& dispersedAlpha)
{
    volScalarField& alpha = *this;

    alpha = scalar(1) - dispersedAlpha;

    // Count the cells the dispersed phase overfills, whose fraction the
    // clip takes to zero: the volume balance of the pressure equation is
    // discontinuous in the pressure there, and its correctors can cycle
    // across the edge of the clip
    nClipped_ = 0;
    largestOverfill_ = 0;

    forAll(alpha, celli)
    {
        if (alpha[celli] < 0)
        {
            nClipped_++;
            largestOverfill_ = Foam::max(largestOverfill_, -alpha[celli]);
        }
    }

    alpha.max(0);
    alpha.min(1);

    correctBoundary(alpha, dispersedAlpha);
    correctAlphaTurbulence();

    // The mass of the phase, where no restart gave it: the fraction times
    // the density
    if (!alphaRhoSet_)
    {
        alphaRho_ = alpha*thermo_->rho();
        alphaRhoSet_ = true;
    }

    correctFluxes();
}


Foam::tmp<Foam::volScalarField> Foam::continuousPhase::alphaFromMass() const
{
    return volScalarField::New
    (
        IOobject::groupName("alphaFromMass", name_),
        alphaRho_/thermo_->rho()
    );
}


void Foam::continuousPhase::transportMass()
{
    volScalarField& M = alphaRho_;

    M = M.oldTime() - mesh().time().deltaT()*fvc::div(alphaRhoPhi_);

    correctAlphaRhoBoundary();
}


Foam::tmp<Foam::fvVectorMatrix> Foam::continuousPhase::divDevRhoReff
(
    volVectorField& U
) const
{
    // The Newtonian terms of the model are subtracted, rebuilt with the
    // same operands in the same order so that the same schemes apply and
    // they cancel to round-off, and added on the harmonic face value of
    // the coefficient. An eddy-viscosity model (linearViscousStress) has
    // the implicit Laplacian and the explicit transpose term on
    // alpha rho nuEff; a Reynolds-stress model (ReynoldsStress), told by
    // its registered stress R, has the Laplacian on nuEff and the
    // transpose term on the molecular nu. Rebuilt on nuEff for the latter,
    // the transpose term would leave a term of the eddy viscosity over.
    const bool reynoldsStress =
        mesh().foundObject<volSymmTensorField>
        (
            IOobject::groupName("R", name_)
        );

    // Each coefficient is built by the model's own expression, so that the
    // terms have the model's names, by which the schemes are looked up
    const volScalarField alphaRho(alphaTurbulence_*rho());
    const volScalarField alphaRhoNuEff(alphaRho*turbulence().nuEff());

    const volScalarField alphaRhoNuDev2
    (
        reynoldsStress
      ? alphaRho*turbulence().nu()
      : alphaRho*turbulence().nuEff()
    );

    const volTensorField dev2GradU(dev2(Foam::T(fvc::grad(U))));

    const surfaceScalarField alphaRhoNuEfff
    (
        "alphaRhoNuEfff",
        harmonicFaceValue(alphaRhoNuEff)
    );

    const surfaceScalarField alphaRhoNuDev2f
    (
        "alphaRhoNuDev2f",
        harmonicFaceValue(alphaRhoNuDev2)
    );

    tmp<fvVectorMatrix> tEqn
    (
        turbulence().divDevRhoReff(U)
      + fvc::div(alphaRhoNuDev2*dev2GradU)
      + fvm::laplacian(alphaRhoNuEff, U)
      - fvc::div(alphaRhoNuDev2f*(mesh().Sf() & fvc::interpolate(dev2GradU)))
      - fvm::laplacian(alphaRhoNuEfff, U)
    );

    if (reynoldsStress)
    {
        // The turbulent stress of a Reynolds-stress model, explicit: the
        // divergence of alpha rho R and the Laplacian of the eddy viscosity
        // it is linearised with (couplingFactor zero), moved from the
        // linear to the harmonic face values of alpha rho and alpha rho nut
        const volSymmTensorField& R =
            mesh().lookupObject<volSymmTensorField>
            (
                IOobject::groupName("R", name_)
            );

        const volScalarField alphaRhoNut(alphaRho*turbulence().nut());

        const surfaceScalarField alphaRhof
        (
            "alphaRhof", harmonicFaceValue(alphaRho)
        );

        const surfaceScalarField alphaRhoNutf
        (
            "alphaRhoNutf", harmonicFaceValue(alphaRhoNut)
        );

        tEqn.ref() -= fvc::div(alphaRho*R);
        tEqn.ref() += fvc::div(alphaRhof*(mesh().Sf() & fvc::interpolate(R)));
        tEqn.ref() -= fvc::laplacian(alphaRhoNut, U, "laplacian(nuEff,U)");
        tEqn.ref() += fvc::laplacian(alphaRhoNutf, U, "laplacian(nuEff,U)");
    }

    return tEqn;
}


Foam::tmp<Foam::volVectorField> Foam::continuousPhase::divTau() const
{
    // The divergence of the effective stress of the liquid per unit volume
    // of liquid, with its sign, explicit: div(alpha_L tau_L) on the face
    // values of divDevRhoReff (the coefficients harmonic, the tensors
    // interpolated) divided by the fraction the operator is built on,
    // alphaTurbulence_, never zero. On the face of a surface the harmonic
    // coefficient vanishes, so the bubbles below it do not take the
    // velocity jump to the liquid above as a shear. fvc::div(devRhoReff)
    // is minus div(alpha_L tau_L).
    const bool reynoldsStress =
        mesh().foundObject<volSymmTensorField>
        (
            IOobject::groupName("R", name_)
        );

    const volVectorField& U = U_;

    const volScalarField alphaRho(alphaTurbulence_*rho());

    // The Newtonian part on nuEff, or on the molecular nu where a
    // Reynolds-stress model carries the turbulent part in R
    const volScalarField alphaRhoNu
    (
        reynoldsStress
      ? alphaRho*turbulence().nu()
      : alphaRho*turbulence().nuEff()
    );

    const surfaceScalarField alphaRhoNuf
    (
        "alphaRhoNuf",
        harmonicFaceValue(alphaRhoNu)
    );

    const volTensorField dev2GradU(dev2(Foam::T(fvc::grad(U))));

    tmp<volVectorField> tdivTau
    (
        fvc::laplacian(alphaRhoNuf, U, "laplacian(nuEff,U)")
      + fvc::div(alphaRhoNuf*(mesh().Sf() & fvc::interpolate(dev2GradU)))
    );

    if (reynoldsStress)
    {
        // Minus the divergence of alpha rho R, on the harmonic face value
        // of alpha rho
        const volSymmTensorField& R =
            mesh().lookupObject<volSymmTensorField>
            (
                IOobject::groupName("R", name_)
            );

        const surfaceScalarField alphaRhof
        (
            "alphaRhof",
            harmonicFaceValue(alphaRho)
        );

        tdivTau.ref() -=
            fvc::div(alphaRhof*(mesh().Sf() & fvc::interpolate(R)));
    }

    tdivTau.ref() /= alphaTurbulence_;

    tdivTau.ref().rename("divTau." + name_);

    return tdivTau;
}


Foam::tmp<Foam::surfaceScalarField> Foam::continuousPhase::harmonicFaceValue
(
    const volScalarField& f
) const
{
    tmp<surfaceScalarField> tff(fvc::interpolate(f));
    surfaceScalarField& ff = tff.ref();

    const labelUList& owner = mesh().owner();
    const labelUList& neighbour = mesh().neighbour();

    forAll(ff, facei)
    {
        const scalar a = f[owner[facei]];
        const scalar b = f[neighbour[facei]];

        ff[facei] = (a + b > 0) ? 2*a*b/(a + b) : 0;
    }

    forAll(ff.boundaryField(), patchi)
    {
        fvsPatchScalarField& ffp = ff.boundaryFieldRef()[patchi];

        if (ffp.coupled())
        {
            const scalarField a(f.boundaryField()[patchi].patchInternalField());
            const scalarField b(f.boundaryField()[patchi].patchNeighbourField());

            forAll(ffp, facei)
            {
                ffp[facei] =
                    (a[facei] + b[facei] > 0)
                  ? 2*a[facei]*b[facei]/(a[facei] + b[facei])
                  : 0;
            }
        }
    }

    return tff;
}


void Foam::continuousPhase::correctAlphaRhoBoundary()
{
    // The fraction times the density on a patch that is not coupled, and
    // the mass of the cell across on a coupled one: with the fraction times
    // the density there the two sides of a processor face would build the
    // mixture density and the hydrostatic pressure gradient from different
    // masses, and their liquid fluxes would differ
    volScalarField::Boundary& Mb = alphaRho_.boundaryFieldRef();
    const volScalarField::Boundary& rhob = thermo_->rho().boundaryField();

    forAll(Mb, patchi)
    {
        if (!Mb[patchi].coupled())
        {
            Mb[patchi] = this->boundaryField()[patchi]*rhob[patchi];
        }
    }

    alphaRho_.correctBoundaryConditions();
}


Foam::tmp<Foam::surfaceScalarField> Foam::continuousPhase::alphaf() const
{
    return alphaf(*this);
}


Foam::tmp<Foam::surfaceScalarField> Foam::continuousPhase::alphafStart() const
{
    return alphaf(this->oldTime());
}


Foam::tmp<Foam::surfaceScalarField> Foam::continuousPhase::alphaf
(
    const volScalarField& alpha
) const
{
    const surfaceScalarField& phi = phiPtr_();

    tmp<surfaceScalarField> talphaf(faceValue(phi, alpha));

    const surfaceScalarField alphaLinear(fvc::interpolate(alpha));

    forAll(phi, facei)
    {
        if (phi[facei] == 0)
        {
            talphaf.ref()[facei] = alphaLinear[facei];
        }
    }

    // The faces between processors as the internal faces they are
    forAll(phi.boundaryField(), patchi)
    {
        if (phi.boundaryField()[patchi].coupled())
        {
            const scalarField& phip = phi.boundaryField()[patchi];
            scalarField& alphafp = talphaf.ref().boundaryFieldRef()[patchi];

            forAll(phip, facei)
            {
                if (phip[facei] == 0)
                {
                    alphafp[facei] = alphaLinear.boundaryField()[patchi][facei];
                }
            }
        }
    }

    return talphaf;
}


void Foam::continuousPhase::setStreams
(
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei
)
{
    surfaceScalarField& phi = phiPtr_();

    // Forced on every patch: on one whose flux the velocity fixes, a
    // fixedValue patch, an assignment would keep the value it has
    phiOwnPtr_() == phiOwn;
    phiNeiPtr_() == phiNei;

    // The flux of the velocity, the net of the two streams: the owner's
    // where it leaves the owner, the neighbour's where it leaves the
    // neighbour, both where they collide, none where they part; one value
    // where the two are one
    // (max and min keep the orientation of a flux, which the product of
    // two oriented fields, a sign and a flux, loses)
    const dimensionedScalar zero(dimVolume/dimTime, 0);

    phi == Foam::max(phiOwn, zero) + Foam::min(phiNei, zero);

    correctFluxes();
}


void Foam::continuousPhase::streamFractions
(
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei,
    surfaceScalarField& alphaOwn,
    surfaceScalarField& alphaNei
) const
{
    // The scheme of the case reconstructs the fraction from the side a
    // flux comes from: given a flux that is positive everywhere it takes
    // the owner's side, negative everywhere the neighbour's (the patch
    // value on the boundary), the cell's value with upwind, the limited
    // reconstruction from that side with a limited scheme
    const dimensionedScalar small(dimVolume/dimTime, VSMALL);
    const volScalarField& alpha0 = this->oldTime();

    alphaOwn = faceValue(Foam::max(phiOwn, small), alpha0);
    alphaNei = faceValue(Foam::min(phiNei, -small), alpha0);
}


Foam::tmp<Foam::surfaceScalarField> Foam::continuousPhase::streamVolumeFlux
(
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei
) const
{
    surfaceScalarField alphaOwn(fvc::interpolate(this->oldTime()));
    surfaceScalarField alphaNei(alphaOwn);
    streamFractions(phiOwn, phiNei, alphaOwn, alphaNei);

    const dimensionedScalar zero(dimVolume/dimTime, 0);

    return alphaOwn*Foam::max(phiOwn, zero) + alphaNei*Foam::min(phiNei, zero);
}


void Foam::continuousPhase::correctFluxes()
{
    // The mass on the boundary from the fraction there, which the mass
    // flux of an entering boundary face takes
    correctAlphaRhoBoundary();

    // The volume flux the pressure counts: each stream with the fraction
    // of the start of the step of the side it leaves
    alphaPhi_ = streamVolumeFlux(phiOwnPtr_(), phiNeiPtr_());

    correctMassFlux();
}


void Foam::continuousPhase::correctMassFlux()
{
    const surfaceScalarField& phiOwn = phiOwnPtr_();
    const surfaceScalarField& phiNei = phiNeiPtr_();

    // Each stream carries the mass of the start of the step of the side
    // it leaves. On a boundary face the outflow carries the cell's mass of
    // the start of the step, so that a cell loses no more than it holds,
    // and the inflow the mass the boundary has now, set from the fraction
    // the direction of the flux gives there; the boundary of the old time
    // is that of the step before
    const volScalarField& M0 = alphaRho_.oldTime();
    const dimensionedScalar small(dimVolume/dimTime, VSMALL);

    const dimensionedScalar zero(dimVolume/dimTime, 0);

    alphaRhoPhiOwn_ =
        faceValue(Foam::max(phiOwn, small), M0)*Foam::max(phiOwn, zero);
    alphaRhoPhiNei_ =
        faceValue(Foam::min(phiNei, -small), M0)*Foam::min(phiNei, zero);

    forAll(alphaRhoPhiOwn_.boundaryField(), patchi)
    {
        fvsPatchScalarField& FOwnp = alphaRhoPhiOwn_.boundaryFieldRef()[patchi];
        fvsPatchScalarField& FNeip = alphaRhoPhiNei_.boundaryFieldRef()[patchi];

        if (FOwnp.coupled())
        {
            continue;
        }

        const scalarField& phip = phiPtr_().boundaryField()[patchi];
        const scalarField& Mp = alphaRho_.boundaryField()[patchi];
        const scalarField M0c(M0.boundaryField()[patchi].patchInternalField());

        forAll(FOwnp, facei)
        {
            FOwnp[facei] = Foam::max(phip[facei], scalar(0))*M0c[facei];
            FNeip[facei] = Foam::min(phip[facei], scalar(0))*Mp[facei];
        }
    }

    alphaRhoPhi_ = alphaRhoPhiOwn_ + alphaRhoPhiNei_;
}


void Foam::continuousPhase::correctThermo()
{
    thermo_->correct();
}


Foam::tmp<Foam::volScalarField> Foam::continuousPhase::alphat() const
{
    typedef ThermalDiffusivity
    <
        PhaseCompressibleTurbulenceModel<continuousPhase>
    > thermalTurbulence;

    return dynamic_cast<const thermalTurbulence&>(turbulence_()).alphat();
}


void Foam::continuousPhase::setPseudoTurbulentDiffusivities
(
    const volSymmTensorField& alphaPT,
    const volSymmTensorField& DPT
)
{
    alphaPT_.reset
    (
        new volSymmTensorField
        (
            IOobject::groupName("alphaPT", name_),
            alphaPT
        )
    );

    DPT_.reset
    (
        new volSymmTensorField(IOobject::groupName("DPT", name_), DPT)
    );
}


void Foam::continuousPhase::solveEnergy(const volScalarField& Q)
{
    solveEnergy
    (
        volScalarField::New
        (
            "K",
            this->mesh(),
            dimensionedScalar(Q.dimensions()/dimTemperature, 0)
        ),
        Q
    );
}


void Foam::continuousPhase::solveEnergy
(
    const volScalarField& K,
    const volScalarField& KT
)
{
    const volScalarField zeroEnthalpy
    (
        IOobject("zeroEnthalpy", mesh().time().timeName(), mesh()),
        mesh(),
        dimensionedScalar(dimPower/dimVolume, 0)
    );

    solveEnergy(K, KT, zeroEnthalpy);
}


void Foam::continuousPhase::solveEnergy
(
    const volScalarField& K,
    const volScalarField& KT,
    const volScalarField& H
)
{
    const volScalarField& rho = thermo_->rho();
    const volScalarField& p = thermo_->p();
    const volScalarField& T = thermo_->T();
    volScalarField& he = thermo_->he();
    volScalarField& M = alphaRho_;
    const scalar deltaT = mesh().time().deltaTValue();

    K_ = 0.5*magSqr(U_);

    // The volume the mass of the phase takes at its density, on which
    // every source and the diffusion are taken: on the fraction the gas
    // leaves, a cell with a fraction of round-off and no mass would take
    // the work of the pressure on that fraction, unbounded per unit mass
    const volScalarField alphaM("alphaM", M/rho);

    const volScalarField alphaEff(thermo_->alphaEff(alphat()));

    // The exchange, implicit in the temperature through the energy
    const volScalarField KbyCpv(K/thermo_->Cpv());

    // The inertia of the residual volume fraction, where less than that is
    // left of the phase: on the rows of the linear system alone, for the
    // solver, not on the balance of the cells (below)
    const volScalarField residualInertia
    (
        Foam::max(residualAlpha_*rho - M, dimensionedScalar(dimDensity, 0))
       /mesh().time().deltaT()
    );

    // The diffusion of the energy, molecular and turbulent, with the
    // pseudo-turbulent tensor where the phase has it, on the harmonic mean
    // of the volume of the mass on the two sides of a face: the face of a
    // cell without mass conducts nothing
    const surfaceScalarField alphaMf(harmonicFaceValue(alphaM));

    tmp<fvScalarMatrix> diffusion
    (
        alphaPT_.valid()
      ? fvm::laplacian
        (
            alphaMf*fvc::interpolate(alphaEff*symmTensor::I + rho*alphaPT_()),
            he
        )
      : fvm::laplacian(alphaMf*fvc::interpolate(alphaEff), he)
    );

    // Every explicit term of the equation, a source per unit volume: the
    // heat of the exchange at the temperature of the start of the solve,
    // the enthalpy the mass received brings, the change of the kinetic
    // energy the equation carries
    volScalarField source
    (
        IOobject("heSource", mesh().time().timeName(), mesh()),
        KT - K*T + KbyCpv*he + H
      - fvc::ddt(M, K_) - convectionDiv(K_)
    );

    // The work of gravity, which the kinetic energy the equation carries
    // takes its change from, where the case has gravity
    if (mesh().foundObject<uniformDimensionedVectorField>("g"))
    {
        const uniformDimensionedVectorField& g =
            mesh().lookupObject<uniformDimensionedVectorField>("g");

        source += M*(U_ & g);
    }

    // The heat the reactions release, per unit volume of the phase
    if (chemistry_.valid() && (he.member() == "h" || he.member() == "e"))
    {
        source += alphaM*chemistry_->Qdot();
    }

    // The work of the pressure: for e the work of the flow and of the
    // compression, div(alphaRhoPhi p/rho) + p (ddt(alphaM) - contErrM/rho),
    // the form of the phase equations of OpenFOAM on the volume of the
    // mass; for h the change of the pressure, alphaM dp/dt
    if (he.member() == "e")
    {
        const volScalarField contErrM(fvc::ddt(M) + fvc::div(alphaRhoPhi_));

        const volScalarField ddtAlphaM
        (
            (alphaM - M.oldTime()/rho.oldTime())/mesh().time().deltaT()
        );

        source -=
            convectionDiv(volScalarField(p/rho))
          + (ddtAlphaM - contErrM/rho)*p;
    }
    else if (thermo_->dpdt())
    {
        source += alphaM*fvc::ddt(p);
    }

    // The equation, implicit in the energy, with the inertia of the
    // residual fraction relaxing the energy of a cell that holds a trace
    // of the phase to the one it has, for the solver
    fvScalarMatrix heEqn
    (
        fvm::ddt(M, he)
      + convection(he)
      - diffusion()
      + fvm::Sp(KbyCpv, he)
      + fvm::Sp(residualInertia, he)
     ==
        source + residualInertia*he
    );

    heEqn.solve();

    // The energy of every cell from its own balance, without the inertia
    // of the residual fraction: the fluxes through its faces at the values
    // the solve gave, convective with the scheme of the case and diffusive
    // as the matrix has them, the exchange implicit in the energy of the
    // cell. The energy is conserved to round-off, and the balance returns
    // the solved value less the residual of the linear solver, the equation
    // being one Euler step without relaxation. A cell below
    // the residual fraction keeps the energy the solve gave it, since its
    // balance is the round-off of fluxes far larger than its mass; the
    // energy the inertia makes there, the solved content less the balance,
    // is reported.
    const surfaceScalarField heFlux
    (
        convectionFlux(he) - diffusion().flux()
    );

    const scalarField divFlux(fvc::div(heFlux)().primitiveField());
    const scalarField& M0 = M.oldTime().primitiveField();
    const scalarField& he0 = he.oldTime().primitiveField();
    const scalarField floorMass(residualAlpha_.value()*rho.primitiveField());
    scalarField& heI = he.primitiveFieldRef();
    scalar floorEnergy = 0;
    label nFloorCells = 0;

    forAll(heI, celli)
    {
        const scalar E =
            M0[celli]*he0[celli]
          + deltaT*(source[celli] - divFlux[celli]);

        const scalar inertia = M[celli] + deltaT*KbyCpv[celli];

        if (M[celli] >= floorMass[celli])
        {
            heI[celli] = E/inertia;
        }
        else
        {
            floorEnergy +=
                (inertia*heI[celli] - E)*mesh().V()[celli];
            nFloorCells++;
        }
    }

    he.correctBoundaryConditions();

    reduce(floorEnergy, sumOp<scalar>());
    reduce(nFloorCells, sumOp<label>());

    if (floorEnergy != 0)
    {
        // The energy the inertia of the residual fraction makes over the
        // step in the cells below it, the solved content less the balance,
        // summed over the mesh [J], and the number of those cells
        Info<< name_ << ": residual fraction energy = " << floorEnergy
            << " J, cells = " << nFloorCells << endl;
    }

    thermo_->correct();
}


const Foam::basicChemistryModel& Foam::continuousPhase::chemistry() const
{
    if (!chemistry_.valid())
    {
        FatalErrorInFunction
            << "Phase " << name_ << " does not react: the case has no "
            << "constant/chemistryProperties." << name_ << "." << nl
            << exit(FatalError);
    }

    return chemistry_();
}


const Foam::basicSpecieMixture& Foam::continuousPhase::composition() const
{
    if (!composition_)
    {
        FatalErrorInFunction
            << "Phase " << name_ << " has no species: its thermo is not a "
            << "rhoReactionThermo." << nl << exit(FatalError);
    }

    return *composition_;
}


void Foam::continuousPhase::solveSpecies()
{
    if (!composition_)
    {
        return;
    }

    PtrList<volScalarField> S(composition_->species().size());
    PtrList<volScalarField> K(composition_->species().size());

    forAll(S, j)
    {
        S.set
        (
            j,
            volScalarField::New
            (
                "S",
                mesh(),
                dimensionedScalar(dimDensity/dimTime, 0)
            )
        );

        K.set
        (
            j,
            volScalarField::New
            (
                "K",
                mesh(),
                dimensionedScalar(dimDensity/dimTime, 0)
            )
        );
    }

    solveSpecies(S, K);
}


void Foam::continuousPhase::solveSpecies
(
    const PtrList<volScalarField>& S,
    const PtrList<volScalarField>& K
)
{
    if (!composition_)
    {
        return;
    }

    const volScalarField& rho = thermo_->rho();
    volScalarField& M = alphaRho_;
    PtrList<volScalarField>& Ys = composition_->Y();
    const scalar deltaT = mesh().time().deltaTValue();
    const label nSpecies = Ys.size();

    // The volume the mass of the phase takes at its density, which the
    // diffusion and the reactions are taken on (solveEnergy)
    const volScalarField alphaM("alphaM", M/rho);

    // The reactions over the step, on the state the phase starts it with
    if (chemistry_.valid())
    {
        chemistry_->solve(deltaT);
    }

    // The molecular and the turbulent diffusivity of the species, with the
    // pseudo-turbulent one where the phase has it, a tensor
    const volScalarField DEff(thermo_->mu()/Sc_ + turbulence_->mut()/Sct_);

    // On the harmonic mean of the volume of the mass on the two sides of
    // a face, as the energy (solveEnergy)
    const surfaceScalarField alphaMf(harmonicFaceValue(alphaM));

    auto speciesDiffusion = [&](volScalarField& Y)
    {
        return
            DPT_.valid()
          ? fvm::laplacian
            (
                alphaMf*fvc::interpolate(DEff*symmTensor::I + rho*DPT_()),
                Y
            )
          : fvm::laplacian(alphaMf*fvc::interpolate(DEff), Y);
    };

    // The inertia of the residual volume fraction, where less than that is
    // left of the phase: on the rows of the linear system alone, for the
    // solver, not on the balance of the cells (below)
    const volScalarField residualInertia
    (
        Foam::max(residualAlpha_*rho - M, dimensionedScalar(dimDensity, 0))
       /mesh().time().deltaT()
    );

    // The explicit part of the mass of every species in every cell at the
    // end of the step: what the cell had, less what the fluxes of the
    // matrix at the values the solve gave took out of it, plus the mass
    // the sources and the reactions make
    PtrList<scalarField> explicitMass(nSpecies);

    const scalarField& M0 = M.oldTime().primitiveField();

    forAll(Ys, j)
    {
        volScalarField& Y = Ys[j];

        explicitMass.set
        (
            j,
            new scalarField
            (
                M0*Y.oldTime().primitiveField() + deltaT*S[j].primitiveField()
            )
        );

        if (chemistry_.valid())
        {
            explicitMass[j] +=
                deltaT*alphaM.primitiveField()*chemistry_->RR(j).field();
        }

        if (j == inertIndex_)
        {
            continue;
        }

        tmp<fvScalarMatrix> diffusion(speciesDiffusion(Y));

        fvScalarMatrix YEqn
        (
            fvm::ddt(M, Y)
          + convection(Y)
          - diffusion()
          + fvm::Sp(K[j], Y)
          + fvm::Sp(residualInertia, Y)
         ==
            S[j] + residualInertia*Y
        );

        // The reactions, per unit volume of the phase
        if (chemistry_.valid())
        {
            YEqn -= alphaM()*chemistry_->RR(j);
        }

        YEqn.solve("Yi");

        // Negative values the linear solver leaves, within its tolerance,
        // carry no flux: the balance below is on the fluxes of the values
        // kept, so above the residual fraction no mass is made
        Y.max(0);

        const surfaceScalarField YFlux
        (
            convectionFlux(Y) - diffusion().flux()
        );

        explicitMass[j] -= deltaT*fvc::div(YFlux)().primitiveField();
    }

    // The mass of every species and of the phase in every cell,
    //     Y_j = A_j/(M + dt K_j),  M = M^* + dt sum_j (S_j - K_j Y_j),
    // with A_j the explicit part and M^* the transported mass: a fixed
    // point in the mass of the cell, a contraction of ratio below the sum
    // of the mass fractions of the solutes where the solvent has no sink,
    // of maxMassIter passes at most. A cell that leaves the passes
    // unconverged closes the balance of every solute on its last mass, the
    // mass being the sum on the mass fractions of the pass before: such
    // cells are counted and reported with their largest change. The solvent
    // takes what the others leave. A cell below the residual fraction
    // keeps the mass fractions the solve gave it, as its energy, and its
    // mass takes what it receives; the mass of the solutes the inertia
    // makes there, the solved content less the balance, is reported.
    scalarField& MI = M.primitiveFieldRef();
    const scalarField floorMass(residualAlpha_.value()*rho.primitiveField());
    scalarList Y(nSpecies);
    scalarList Kc(nSpecies);
    scalarList A(nSpecies);
    scalar floorSolute = 0;
    label nFloorCells = 0;
    label nUnconverged = 0;
    scalar maxChange = 0;

    forAll(MI, celli)
    {
        forAll(Y, j)
        {
            Y[j] = Ys[j][celli];
            Kc[j] = K[j][celli];
            A[j] = explicitMass[j][celli];
        }

        scalar Mnew = MI[celli];
        scalar change = 0;
        bool converged = false;

        for (label pass = 0; pass < maxMassIter_; pass++)
        {
            // The mass of the phase, from the mass received of every
            // species at the mass fractions of the pass
            Mnew = MI[celli];

            forAll(Y, j)
            {
                Mnew += deltaT*(S[j][celli] - Kc[j]*Y[j]);
            }

            if (Mnew <= 0)
            {
                break;
            }

            change = 0;
            scalar Yinert = 1;

            forAll(Y, j)
            {
                if (j == inertIndex_)
                {
                    continue;
                }

                const scalar Ynew = A[j]/(Mnew + deltaT*Kc[j]);
                change = Foam::max(change, mag(Ynew - Y[j]));
                Y[j] = Ynew;
                Yinert -= Ynew;
            }

            change = Foam::max(change, mag(Yinert - Y[inertIndex_]));
            Y[inertIndex_] = Yinert;

            if (change <= 1e-15)
            {
                converged = true;
                break;
            }
        }

        if (Mnew >= floorMass[celli])
        {
            if (!converged)
            {
                nUnconverged++;
                maxChange = Foam::max(maxChange, change);
            }

            forAll(Y, j)
            {
                Ys[j][celli] = Y[j];
            }

            MI[celli] = Mnew;
        }
        else
        {
            // Below the residual fraction: the mass of the phase takes
            // what it receives at the mass fractions the solve gave
            Mnew = MI[celli];
            nFloorCells++;

            forAll(Y, j)
            {
                Mnew += deltaT*(S[j][celli] - Kc[j]*Ys[j][celli]);
            }

            forAll(Y, j)
            {
                if (j != inertIndex_)
                {
                    floorSolute +=
                        mag
                        (
                            Mnew*Ys[j][celli]
                          - A[j] + deltaT*Kc[j]*Ys[j][celli]
                        )*mesh().V()[celli];
                }
            }

            MI[celli] = Mnew;
        }
    }

    forAll(Ys, j)
    {
        Ys[j].correctBoundaryConditions();
    }

    correctAlphaRhoBoundary();

    reduce(nUnconverged, sumOp<label>());
    reduce(maxChange, maxOp<scalar>());

    // Every step that leaves a cell unconverged says so, with the limit
    // reached and the input that raises it
    if (nUnconverged > 0)
    {
        WarningInFunction
            << name_ << ": species mass not converged in maxMassIter = "
            << maxMassIter_ << " passes, cells = " << nUnconverged
            << ", max change = " << maxChange << endl;
    }

    reduce(floorSolute, sumOp<scalar>());
    reduce(nFloorCells, sumOp<label>());

    if (floorSolute != 0)
    {
        // The mass of the solutes the inertia of the residual fraction
        // makes over the step in the cells below it, the magnitude of the
        // solved content less the balance, summed over the mesh [kg], and
        // the number of those cells
        Info<< name_ << ": residual fraction solute mass = " << floorSolute
            << " kg, cells = " << nFloorCells << endl;
    }
}


void Foam::continuousPhase::addSpeciesMass
(
    const PtrList<volScalarField>& dm
)
{
    const scalar deltaT = mesh().time().deltaTValue();
    composition();
    PtrList<volScalarField>& Ys = composition_->Y();
    scalarField& M = alphaRho_.primitiveFieldRef();

    forAll(M, celli)
    {
        scalar added = 0;

        forAll(dm, j)
        {
            added += dm[j][celli]*deltaT;
        }

        if (added <= 0)
        {
            continue;
        }

        const scalar mass = M[celli];

        forAll(Ys, j)
        {
            Ys[j][celli] =
                (mass*Ys[j][celli] + dm[j][celli]*deltaT)/(mass + added);
        }

        M[celli] = mass + added;
    }

    forAll(Ys, j)
    {
        Ys[j].correctBoundaryConditions();
    }

    correctAlphaRhoBoundary();
}


void Foam::continuousPhase::correctAlphaTurbulence()
{
    alphaTurbulence_ = Foam::max(*this, residualAlpha_);
}


void Foam::continuousPhase::correctTurbulence()
{
    correctAlphaTurbulence();
    turbulence_->correct();
}


// ************************************************************************* //
