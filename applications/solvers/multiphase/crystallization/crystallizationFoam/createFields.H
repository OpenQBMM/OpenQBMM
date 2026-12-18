#include "createRDeltaT.H"

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, pimple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p.name());

Switch solveFlow
(
    pimple.dict().getOrDefault<bool>("solveFlow", true)
);

const word temperatureMode
(
    pimple.dict().getOrDefault<word>("temperatureMode", "transport")
);

autoPtr<Function1<scalar>> prescribedTemperature;

if (temperatureMode == "prescribed")
{
    prescribedTemperature =
        Function1<scalar>::New
        (
            "prescribedTemperature",
            pimple.dict(),
            &runTime
        );
}
else if (temperatureMode != "transport")
{
    FatalIOErrorInFunction(pimple.dict())
        << "Unknown temperatureMode '" << temperatureMode << "'. Valid "
        << "options are 'transport' and 'prescribed'."
        << exit(FatalIOError);
}

Info<< "Temperature mode: " << temperatureMode << nl << endl;

singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

// Expose nu as a registered volScalarField for aggregation kernels that look
// up nu from the mesh registry.
volScalarField nu
(
    IOobject
    (
        "nu",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    turbulence->nu()
);

// Expose epsilon for laminar/reduced-order cases whose turbulence model does
// not register an epsilon field.
autoPtr<volScalarField> epsilonFallback;

if (!mesh.foundObject<volScalarField>("epsilon"))
{
    epsilonFallback.reset
    (
        new volScalarField
        (
            IOobject
            (
                "epsilon",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            turbulence->epsilon()
        )
    );
}

#include "createMRF.H"
#include "createFvOptions.H"

Info<< "Reading temperature and solute fields\n" << endl;

volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField C
(
    IOobject
    (
        "C",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField alphat
(
    IOobject
    (
        "alphat",
        runTime.timeName(),
        mesh,
        temperatureMode == "transport"
      ? IOobject::MUST_READ
      : IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("alphat", dimViscosity, 0.0)
);

IOdictionary populationBalanceProperties
(
    IOobject
    (
        "populationBalanceProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const word populationBalanceModelName
(
    populationBalanceProperties.lookup("populationBalanceModel")
);

const dictionary& crystalCoeffs =
    populationBalanceProperties.subDict
    (
        populationBalanceModelName + "Coeffs"
    );

dimensionedScalar Pr
(
    "Pr",
    dimless,
    crystalCoeffs.getOrDefault<scalar>("Pr", 1.0)
);

dimensionedScalar Prt
(
    "Prt",
    dimless,
    crystalCoeffs.getOrDefault<scalar>("Prt", 1.0)
);

dimensionedScalar molarDiff
(
    "molarDiff",
    dimViscosity,
    crystalCoeffs.getOrDefault<scalar>("molarDiff", 1.0e-9)
);

dimensionedScalar Sct
(
    "Sct",
    dimless,
    crystalCoeffs.getOrDefault<scalar>("Sct", 0.7)
);

autoPtr<solutionSaturationModel> saturationModel;

if (crystalCoeffs.found("saturationModel"))
{
    saturationModel =
        solutionSaturationModel::New
        (
            crystalCoeffs.subDict("saturationModel"),
            mesh
        );
}

volScalarField Csat
(
    IOobject
    (
        "Csat",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimDensity, 0.0),
    fvPatchFieldBase::zeroGradientType()
);

if (saturationModel)
{
    Csat = saturationModel->Csat(T);
    Csat.correctBoundaryConditions();
}

volScalarField sigma
(
    IOobject
    (
        "sigma",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    fvPatchFieldBase::zeroGradientType()
);

if (saturationModel)
{
    sigma =
        (C - Csat)/max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL));
}
sigma.correctBoundaryConditions();

uniformDimensionedScalarField rhop
(
    IOobject
    (
        "rhop",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    dimensionedScalar::getOrDefault
    (
        "rhop",
        crystalCoeffs,
        dimDensity,
        1000.0
    )
);
rhop.store();

const wordList requiredImpurities
(
    crystallizationPopulationBalanceModel::requiredImpurityFields
    (
        populationBalanceModelName,
        crystalCoeffs
    )
);

PtrList<volScalarField> impurities(requiredImpurities.size());

forAll(requiredImpurities, i)
{
    Info<< "Reading impurity field " << requiredImpurities[i] << nl << endl;

    impurities.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                requiredImpurities[i],
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
    );
}

autoPtr<crystallizationPopulationBalanceModel> populationBalance
(
    crystallizationPopulationBalanceModel::New
    (
        "populationBalance",
        populationBalanceProperties,
        phi
    )
);

if (impurities.size() != populationBalance->impurityFieldNames().size())
{
    FatalErrorInFunction
        << "Mismatch between loaded impurity fields " << requiredImpurities
        << " and model impurity fields "
        << populationBalance->impurityFieldNames()
        << exit(FatalError);
}
