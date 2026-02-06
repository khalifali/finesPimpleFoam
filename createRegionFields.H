Info<< "Reading region field\n" << endl;
volScalarField region
(
    IOobject
    (
        "region",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Region labels
const label REGION_FLUID = 0;
const label REGION_PLATE = 1;
const label REGION_COFFEE = 3;

// Initialize mobile and deposited fines fields
volScalarField Cmobile
(
    IOobject
    (
        "Cmobile",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("Cmobile", dimMass/dimVolume, 0.0)
);

volScalarField Cdeposited
(
    IOobject
    (
        "Cdeposited",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("Cdeposited", dimMass/dimVolume, 0.0)
);

// Porosity and permeability fields
volScalarField porosity
(
    IOobject
    (
        "porosity",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("porosity", dimless, 1.0)
);

volScalarField permeability
(
    IOobject
    (
        "permeability",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("permeability", dimArea, 1.0)
);
