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
scalar pRefValue = 0;
setRefCell(p, pimple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p.name());

singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

#include "createMRF.H"

Info<< "Reading field T\n" << endl;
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

const bool solveFlow(pimple.dict().getOrDefault("solveFlow", true));

// The temperature is transported, or a function of time
const word temperatureMode
(
    pimple.dict().getOrDefault<word>("temperatureMode", "transport")
);

const bool transportT(temperatureMode == "transport");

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
else if (!transportT)
{
    FatalIOErrorInFunction(pimple.dict())
        << "Unknown temperatureMode " << temperatureMode << nl
        << "    Valid ones are transport and prescribed." << nl
        << exit(FatalIOError);
}

Info<< "Temperature: " << temperatureMode << nl << endl;

const dimensionedScalar Pr
(
    "Pr",
    dimless,
    transportT ? laminarTransport.get<scalar>("Pr") : scalar(1)
);

const dimensionedScalar Prt
(
    "Prt",
    dimless,
    transportT ? laminarTransport.get<scalar>("Prt") : scalar(1)
);

volScalarField alphat
(
    IOobject
    (
        "alphat",
        runTime.timeName(),
        mesh,
        transportT ? IOobject::MUST_READ : IOobject::NO_READ,
        transportT ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimViscosity, Zero)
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

// The species of the solution: the solute, then the impurities
wordList speciesNames;

{
    const dictionary& coeffs =
        populationBalanceProperties.optionalSubDict
        (
            populationBalanceProperties.get<word>("populationBalanceModel")
          + "Coeffs"
        );

    if (coeffs.found("soluteExchange"))
    {
        speciesNames.append
        (
            coeffs.subDict("soluteExchange").getOrDefault<word>("solute", "C")
        );
    }

    if (coeffs.found("impurities"))
    {
        for (const entry& impurity : coeffs.subDict("impurities"))
        {
            speciesNames.append(impurity.dict().get<word>("field"));
        }
    }
}

const dimensionedScalar Sct
(
    "Sct",
    dimless,
    speciesNames.size() ? laminarTransport.get<scalar>("Sct") : scalar(1)
);

PtrList<volScalarField> species(speciesNames.size());
PtrList<dimensionedScalar> diffusivities(speciesNames.size());

forAll(species, i)
{
    Info<< "Reading field " << speciesNames[i] << nl << endl;

    species.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                speciesNames[i],
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        )
    );

    diffusivities.set
    (
        i,
        new dimensionedScalar
        (
            speciesNames[i],
            dimViscosity,
            laminarTransport.subDict("diffusivities")
        )
    );
}

#include "createFvOptions.H"

autoPtr<populationBalanceModel> populationBalance
(
    populationBalanceModel::New
    (
        "populationBalance",
        populationBalanceProperties,
        phi
    )
);
