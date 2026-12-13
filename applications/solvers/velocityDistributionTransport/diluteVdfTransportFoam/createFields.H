#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

Info<< "Reading phaseProperties\n" << endl;

IOdictionary phaseProperties
(
    IOobject
    (
        "phaseProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// The particles are transported without an energy equation and without
// virtual mass: the solver stops on solveEnergy on, and on a heatTransfer or
// virtualMass entry selecting a model other than none, as the type of its
// sub-dictionary or as its word
if (phaseProperties.getOrDefault<Switch>("solveEnergy", false))
{
    FatalIOErrorInFunction(phaseProperties)
        << "solveEnergy is on: the solver transports the particles without"
        << " an energy equation." << nl
        << "    Remove the entry solveEnergy or set it off." << nl
        << exit(FatalIOError);
}

{
    // The entry, and what the particles are transported without
    const std::pair<const char*, const char*> refused[] =
    {
        {"heatTransfer", "an energy equation"},
        {"virtualMass", "virtual mass"}
    };

    for (const auto& r : refused)
    {
        const entry* ePtr =
            phaseProperties.findEntry(r.first, keyType::LITERAL);

        if (!ePtr)
        {
            continue;
        }

        const word model
        (
            ePtr->isDict()
          ? ePtr->dict().get<word>("type")
          : ePtr->get<word>()
        );

        if (model != "none")
        {
            FatalIOErrorInFunction
            (
                ePtr->isDict() ? ePtr->dict() : phaseProperties
            )   << r.first << " selects the model " << model
                << ": the solver transports the particles without "
                << r.second << "." << nl
                << "    Remove the entry " << r.first << "." << nl
                << exit(FatalIOError);
        }
    }
}

word dilutePhaseName(phaseProperties.lookup("dilutePhase"));
word fluidName(phaseProperties.lookup("continuousPhase"));

autoPtr<phaseModel> phase1
(
    new phaseModel
    (
        mesh,
        phaseProperties,
        fluidName
    )
);

rhoThermo& thermo1 = phase1->thermo();
volScalarField& p = thermo1.p();
volScalarField& alpha1 = phase1();
surfaceScalarField& phi1 = phase1->phi();
surfaceScalarField& alphaPhi1 = phase1->alphaPhi();
surfaceScalarField& alphaRhoPhi1 = phase1->alphaRhoPhi();
volScalarField& rho1 = thermo1.rho();
const volScalarField psi1 = thermo1.psi();

autoPtr<phaseModel> phase2
(
    new vdfPhaseModel
    (
        mesh,
        phaseProperties,
        dilutePhaseName
    )
);

volScalarField& alpha2(phase2());
rhoThermo& thermo2 = phase2->thermo();
volScalarField& rho2 = thermo2.rho();
const volScalarField psi2 = thermo2.psi();
surfaceScalarField& phi2 = phase2->phi();
surfaceScalarField& alphaPhi2 = phase2->alphaPhi();
surfaceScalarField& alphaRhoPhi2 = phase2->alphaRhoPhi();

alpha1 = 1.0 - alpha2;
alphaPhi1 = fvc::interpolate(alpha1)*phi1;
alphaRhoPhi1 = fvc::interpolate(rho1)*alphaPhi1;

alphaPhi2 = fvc::interpolate(alpha2)*phi2;
alphaRhoPhi2 = fvc::interpolate(rho2)*alphaPhi2;

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell
(
    p,
    pimple.dict(),
    pRefCell,
    pRefValue
);

mesh.setFluxRequired(p.name());

dimensionedScalar pMin
(
    "pMin",
    dimPressure,
    phaseProperties
);

autoPtr<phasePair> pair
(
    new orderedPhasePair
    (
        phase2,
        phase1,
        g,
        dimensionedScalar::lookupOrDefault
        (
            "sigma",
            phaseProperties,
            dimensionSet(1, 0, -2, 0, 0),
            0.0
        ),
        phaseProperties.subDict("aspectRatio")
    )
);

autoPtr<dragModel> drag
(
    dragModel::New
    (
        phaseProperties.subDict("drag"),
        pair()
    )
);

// The drag of a node is taken per unit volume of its particles, which the
// segregated model, a coefficient of the pair of phases, does not give
if (drag->type() == "segregated")
{
    FatalIOErrorInFunction(phaseProperties.subDict("drag"))
        << "The drag model segregated gives no drag coefficient per unit"
        << " volume of the particles of a node, which the equations of the"
        << " nodes take" << exit(FatalIOError);
}

autoPtr<liftModel> lift;

if (phaseProperties.found("lift"))
{
    lift =
        liftModel::New
        (
            phaseProperties.subDict("lift"),
            pair()
        );
}

autoPtr<wallLubricationModel> wallLubrication;

if (phaseProperties.found("wallLubrication"))
{
    wallLubrication =
        wallLubricationModel::New
        (
            phaseProperties.subDict("wallLubrication"),
            pair()
        );
}

autoPtr<turbulentDispersionModel> turbulentDispersion;

if (phaseProperties.found("turbulentDispersion"))
{
    turbulentDispersion =
        turbulentDispersionModel::New
        (
            phaseProperties.subDict("turbulentDispersion"),
            pair()
        );

    // The dispersion of a node per unit volume of its particles is taken
    // on its fraction bounded below by the residual fraction
    if
    (
        turbulentDispersion->type() != "none"
     && phase2->residualAlpha().value() <= 0
    )
    {
        FatalIOErrorInFunction(phaseProperties.subDict(phase2->name()))
            << "Turbulent dispersion requires a positive residualAlpha of "
            << phase2->name() << exit(FatalIOError);
    }
}

#include "createMRF.H"
#include "createFvOptions.H"
