// Coffee fines transport equation with deposition and erosion

// Calculate shear stress (simplified for now)
volScalarField shearStress
(
    IOobject
    (
        "shearStress",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mag(fvc::grad(U)) * viscosity->nu()() * rhof // Fixed
);


// Calculate hydraulic diameter based on porosity
volScalarField dh
(
    IOobject
    (
        "dh",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("dh", dimLength, GREAT) // Default to large value
);

// Only calculate for coffee region
forAll(mesh.C(), celli)
{
    if (region[celli] == REGION_COFFEE)
    {
        scalar eps = porosity[celli];
        // Add small number to avoid division by zero
        dh[celli] = dp.value() * eps / max(1.0 - eps, 1e-15) * (2.0/3.0) * sphericity.value();
    }
    // Fluid and plate regions keep GREAT value
}


// Calculate size ratio with protection
volScalarField sizeRatio
(
    IOobject
    (
        "sizeRatio",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("sizeRatio", dimless, 0.0)
);

forAll(mesh.C(), celli)
{
    if (region[celli] == REGION_COFFEE && dh[celli] > 1e-15)
    {
        sizeRatio[celli] = df.value() / dh[celli];
    }
    // Other regions remain 0.0
}


// Calculate erosion rate coefficient
volScalarField erosionCoeff
(
    IOobject
    (
        "erosionCoeff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("erosionCoeff", dimless/dimLength, 0.0)
);

forAll(mesh.C(), celli)
{
    if (region[celli] == REGION_COFFEE && Cdeposited[celli] > SMALL)
    {
        // Erosion occurs if shear stress exceeds critical AND size ratio < max
        if (shearStress[celli] > tauCritical.value() && 
            sizeRatio[celli] < sizeRatioMax.value())
        {
            erosionCoeff[celli] = ke.value();
        }
    }
}

// Calculate deposition rate coefficient
volScalarField depositionCoeff
(
    IOobject
    (
        "depositionCoeff",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("depositionCoeff", dimless/dimLength, 0.0)
);

forAll(mesh.C(), celli)
{
    if (region[celli] == REGION_COFFEE)
    {
        depositionCoeff[celli] = kd.value();
    }
}

// // Source terms for deposition and erosion
// volScalarField depositionRate
// (
//     IOobject
//     (
//         "depositionRate",
//         runTime.timeName(),
//         mesh,
//         IOobject::NO_READ,
//         IOobject::AUTO_WRITE
//     ),
//     depositionCoeff * mag(U) * Cmobile
// );

// volScalarField erosionRate
// (
//     IOobject
//     (
//         "erosionRate",
//         runTime.timeName(),
//         mesh,
//         IOobject::NO_READ,
//         IOobject::AUTO_WRITE
//     ),
//     erosionCoeff * mag(U) * Cdeposited
// );

// In CEqn.H, update the existing fields instead of creating new ones:                                             
depositionRate = depositionCoeff * mag(U) * Cmobile;                                                               erosionRate = erosionCoeff * mag(U) * Cdeposited;  

// Transport equation for mobile fines
{
    fvScalarMatrix CEqn
    (
        fvm::ddt(Cmobile)
      + fvm::div(phi, Cmobile)
      ==
        fvModels.source(Cmobile)
      + erosionRate
      - depositionRate
    );

    CEqn.relax();
    fvConstraints.constrain(CEqn);
    CEqn.solve();
    fvConstraints.constrain(Cmobile);
    
    // Ensure non-negative
    Cmobile = max(Cmobile, dimensionedScalar("zero", dimMass/dimVolume, 0.0));
}

// Update deposited fines (no advection, only source terms)
{
    fvScalarMatrix CdepEqn
    (
        fvm::ddt(Cdeposited)
      ==
        depositionRate
      - erosionRate
    );

    CdepEqn.solve();
    
    // Ensure non-negative
    Cdeposited = max(Cdeposited, dimensionedScalar("zero", dimMass/dimVolume, 0.0));
}

// Update total fines concentration
C = Cmobile + Cdeposited;

// Update porosity and permeability based on new deposited fines
//#include "updatePorosityPermeability.H"

