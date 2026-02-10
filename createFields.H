/*---------------------------------------------------------------------------* \
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.1
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

Description
    Creates fields for pimpleFoam with fines transport

\*---------------------------------------------------------------------------*/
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


// Read fines transport properties dictionary
Info<< "Reading fines transport properties\n" << endl;
IOdictionary finesProperties
(
    IOobject
    (
        "finesTransportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

// Get the finesTransport sub-dictionary
const dictionary& finesTransport = finesProperties.subDict("finesTransport");

// Read fines mass fraction and coffee properties
dimensionedScalar finesMassFraction("finesMassFraction", dimless, finesTransport);
dimensionedScalar initialMobileFraction("initialMobileFraction", dimless, finesTransport);
dimensionedScalar rhoCoffee("rhoCoffee", dimDensity, finesTransport);
dimensionedScalar rhoFines("rhoFines", dimDensity, finesTransport);

// Transport parameters
dimensionedScalar df("df", dimLength, finesTransport);
dimensionedScalar kd("kd", dimless/dimLength, finesTransport);
dimensionedScalar ke("ke", dimless/dimLength, finesTransport);
dimensionedScalar gammaDep("gammaDep", dimVolume/dimMass, finesTransport);

// Erosion conditions
dimensionedScalar tauCritical("tauCritical", dimPressure, finesTransport);
dimensionedScalar sizeRatioMax("sizeRatioMax", dimless, finesTransport);
dimensionedScalar swellCoeff("swellCoeff", dimless, finesTransport);

// Porous media properties
dimensionedScalar cF_plate("cF_plate", dimless, finesTransport);
dimensionedScalar dp("dp", dimLength, finesTransport);
dimensionedScalar sphericity("sphericity", dimless, finesTransport);

// Region-specific properties - from sub-sub-dictionaries
const dictionary& plateRegion = finesTransport.subDict("plateRegion");
const dictionary& coffeeRegion = finesTransport.subDict("coffeeRegion");

dimensionedScalar platePorosity("platePorosity", dimless, plateRegion);
dimensionedScalar platePermeability("platePermeability", dimArea, plateRegion);

dimensionedScalar initialPorosity("initialPorosity", dimless, coffeeRegion);
dimensionedScalar initialPermeability("initialPermeability", dimArea, coffeeRegion);


// ============================================================
// Read region and fines fields
// ============================================================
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

// Total fines concentration field (for transport equation)
Info<< "Reading/creating field C (total coffee fines concentration)\n" << endl;
volScalarField C
(
    IOobject
    (
        "C",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("C", dimMass/dimVolume, 0.0)
);

// ============================================================
// Create maxPorosity field (calculated from initialPorosity)
// ============================================================
Info<< "Creating maxPorosity field" << endl;
volScalarField maxPorosity
(
    IOobject
    (
        "maxPorosity",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("maxPorosity", dimless, 1.0)
);

// ============================================================
// Create effective particle diameter field
// ============================================================
Info<< "Creating dp_eff field" << endl;
volScalarField dp_eff
(
    IOobject
    (
        "dp_eff",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dp  // Initialize with constant dp value
);

// ============================================================
// Initialize fields based on region
// ============================================================
// These fields are created DURING simulation in CEqn.H
bool hasRuntimeFields = 
    exists(runTime.timePath()/"depositionRate") ||
  exists(runTime.timePath()/"erosionRate");

bool firstRun = !hasRuntimeFields;
Info << (firstRun ? "First run" : "Restart: runtime fields exist") << endl;

//Info<< "Initializing porosity, permeability, and fines fields" << endl;

scalar totalCoffeeVolume = 0.0;
scalar totalFinesMass = 0.0;

forAll(mesh.C(), celli)
{
    scalar reg = region[celli];
    scalar cellVolume = mesh.V()[celli];
    
    if (reg == REGION_FLUID)
    {
        porosity[celli] = 1.0;
        permeability[celli] = 1.0; // Very high for fluid
        Cmobile[celli] = 0.0;
        Cdeposited[celli] = 0.0;
        maxPorosity[celli] = 1.0;
        dp_eff[celli] = dp.value();
    }
    else if (reg == REGION_PLATE)
    {
        porosity[celli] = platePorosity.value();
        permeability[celli] = platePermeability.value();
        Cmobile[celli] = 0.0;
        Cdeposited[celli] = 0.0;
        maxPorosity[celli] = platePorosity.value();
        dp_eff[celli] = dp.value();
    }

else if (reg == REGION_COFFEE)                                                                                                                        
{                                                                                                                                                     
    if (firstRun)                                                                                                                                     
    {                                                                                                                                                 
        // FIRST RUN ONLY: Calculate reference state and initial values                                                                              
        
        // Calculate TRUE maximum porosity (without fines)                                                                                            
        // ε_max = 1 - (coarse coffee solids volume fraction)                                                                                         
        // coarse solids fraction = (1 - ε_initial) × (1 - f_fines)                                                                                   
        scalar coarseFraction = (1.0 - initialPorosity.value()) *                                                                                     
                                (1.0 - finesMassFraction.value());                                                                                    
        maxPorosity[celli] = 1.0 - coarseFraction;  // ≈ 0.3825                                                                                       
        
        // Use MEASURED initial porosity (0.35)                                                                                                       
        porosity[celli] = initialPorosity.value();                                                                                                    
        permeability[celli] = initialPermeability.value();                                                                                            
        dp_eff[celli] = dp.value();                                                                                                                   
        
        // Initialize fines in coffee region                                                                                                          
        scalar coffeeMass = rhoCoffee.value() * (1.0 - initialPorosity.value()) * cellVolume;                                                         
        scalar cellTotalFinesMass = coffeeMass * finesMassFraction.value();                                                                           
        scalar mobileFinesMass = cellTotalFinesMass * initialMobileFraction.value();                                                                  
        scalar depositedFinesMass = cellTotalFinesMass * (1.0 - initialMobileFraction.value());                                                       
        
        Cmobile[celli] = mobileFinesMass / cellVolume;                                                                                                
        Cdeposited[celli] = depositedFinesMass / cellVolume;                                                                                          
        C[celli] = Cmobile[celli] + Cdeposited[celli];                                                                                                
        
        // Check consistency between initial porosity and maxPorosity                                                                                 
        scalar depositedVolume = Cdeposited[celli] * cellVolume / rhoFines.value();                                                                   
        scalar mobileVolume = Cmobile[celli] * cellVolume / rhoFines.value();                                                                         
        scalar calculatedPorosity = maxPorosity[celli]                                                                                                
                                  - depositedVolume / cellVolume                                                                                      
                                  - swellCoeff.value() * mobileVolume / cellVolume;                                                                   
        
        // They should match (within rounding)                                                                                                        
        if (abs(porosity[celli] - calculatedPorosity) > 1e-6)                                                                                         
        {                                                                                                                                             
            WarningInFunction                                                                                                                         
                << "Porosity inconsistency in cell " << celli                                                                                         
                << ": measured=" << porosity[celli]                                                                                                   
                << ", calculated=" << calculatedPorosity                                                                                              
                << ", maxPorosity=" << maxPorosity[celli]                                                                                             
                << ", depositedFines=" << Cdeposited[celli]                                                                                           
                << ", mobileFines=" << Cmobile[celli] << endl;                                                                                        
        }                                                                                                                                             
        
        totalFinesMass += cellTotalFinesMass;                                                                                                         
    }                                                                                                                                                 
    else                                                                                                                                              
    {                                                                                                                                                 
        // RESTART: All fields (maxPorosity, porosity, permeability, dp_eff,                                                                         
        // Cmobile, Cdeposited) are already read from files                                                                                          
        // Just ensure C is consistent                                                                                                                
        C[celli] = Cmobile[celli] + Cdeposited[celli];                                                                                                
        
        // Track current fines mass for statistics                                                                                                    
        scalar currentFinesMass = (Cmobile[celli] + Cdeposited[celli]) * cellVolume;                                                                  
        totalFinesMass += currentFinesMass;                                                                                                           
        
        // Optional sanity check: Verify maxPorosity is consistent                                                                                    
        // (It should be, since we're reading it from file with Fix 1)                                                                                
        scalar coarseFraction = (1.0 - initialPorosity.value()) *                                                                                     
                                (1.0 - finesMassFraction.value());                                                                                    
        scalar theoreticalMaxPorosity = 1.0 - coarseFraction;                                                                                         
        
        if (abs(maxPorosity[celli] - theoreticalMaxPorosity) > 1e-6)                                                                                  
        {                                                                                                                                             
            WarningInFunction                                                                                                                         
                << "maxPorosity mismatch in cell " << celli                                                                                           
                << ": stored=" << maxPorosity[celli]                                                                                                  
                << ", theoretical=" << theoreticalMaxPorosity << endl;                                                                                
        }                                                                                                                                             
    }                                                                                                                                                 
    
    totalCoffeeVolume += cellVolume;                                                                                                                  
 }                                                                                                                                                     
    // else if (reg == REGION_COFFEE)
    // {
    //     // Calculate TRUE maximum porosity (without fines)
    //     // ε_max = 1 - (coarse coffee solids volume fraction)
    //     // coarse solids fraction = (1 - ε_initial) × (1 - f_fines)
    //     scalar coarseFraction = (1.0 - initialPorosity.value()) * 
    //                             (1.0 - finesMassFraction.value());
    //     maxPorosity[celli] = 1.0 - coarseFraction;  // ≈ 0.3825

 
    //     // Use MEASURED initial porosity (0.35)
    //     porosity[celli] = initialPorosity.value();
    //     permeability[celli] = initialPermeability.value();
    //     dp_eff[celli] = dp.value();
        
    //     // Initialize fines in coffee region
    //     scalar coffeeMass = rhoCoffee.value() * (1.0 - initialPorosity.value()) * cellVolume;
    //     scalar cellTotalFinesMass = coffeeMass * finesMassFraction.value();
    //     scalar mobileFinesMass = cellTotalFinesMass * initialMobileFraction.value();
    //     scalar depositedFinesMass = cellTotalFinesMass * (1.0 - initialMobileFraction.value());
        
    //     Cmobile[celli] = mobileFinesMass / cellVolume;
    //     Cdeposited[celli] = depositedFinesMass / cellVolume;
    //     C[celli] = Cmobile[celli] + Cdeposited[celli];
        
    //     // Check consistency between initial porosity and maxPorosity
    //     scalar depositedVolume = Cdeposited[celli] * cellVolume / rhoFines.value();
    //     scalar mobileVolume = Cmobile[celli] * cellVolume / rhoFines.value();
    //     scalar calculatedPorosity = maxPorosity[celli] 
    //                               - depositedVolume / cellVolume
    //                               - swellCoeff.value() * mobileVolume / cellVolume;
        
    //     // They should match (within rounding)
    //     if (abs(porosity[celli] - calculatedPorosity) > 1e-6)
    //     {
    //         WarningInFunction
    //             << "Porosity inconsistency in cell " << celli 
    //             << ": measured=" << porosity[celli]
    //             << ", calculated=" << calculatedPorosity 
    //             << ", maxPorosity=" << maxPorosity[celli]
    //             << ", depositedFines=" << Cdeposited[celli]
    //             << ", mobileFines=" << Cmobile[celli] << endl;
    //     }
        
    //     totalCoffeeVolume += cellVolume;
    //     totalFinesMass += cellTotalFinesMass;
    // }
}

// Calculate statistics with parallel safety
scalar localCoffeeVolume = totalCoffeeVolume;
scalar localFinesMass = totalFinesMass;
scalar localMobileMass = fvc::domainIntegrate(Cmobile).value();
scalar localDepositedMass = fvc::domainIntegrate(Cdeposited).value();

// Reduce across all processors
reduce(localCoffeeVolume, sumOp<scalar>());
reduce(localFinesMass, sumOp<scalar>());
reduce(localMobileMass, sumOp<scalar>());
reduce(localDepositedMass, sumOp<scalar>());

// Only calculate averages on processor 0 to avoid duplicate output
if (Pstream::master())
{
    Info<< "Coffee region initialization:" << nl
        << "    Total coffee volume: " << localCoffeeVolume << " m³" << nl
        << "    Total fines mass: " << localFinesMass << " kg" << nl;
    
    if (localCoffeeVolume > SMALL)
    {
        Info<< "    Avg mobile fines: " << localMobileMass/localCoffeeVolume << " kg/m³" << nl
            << "    Avg deposited fines: " << localDepositedMass/localCoffeeVolume << " kg/m³" << endl;
    }
    else
    {
        Info<< "    WARNING: No coffee cells in computational domain!" << endl;
    }
}

// Write initial fields
C.write();
porosity.write();
permeability.write();
Cmobile.write();
Cdeposited.write();
maxPorosity.write();
dp_eff.write();


 // Deposition and erosion rate fields
Info<< "Creating depositionRate and erosionRate fields" << endl;
volScalarField depositionRate
(
    IOobject
    (
        "depositionRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("depositionRate", dimMass/dimVolume/dimTime, 0.0)
    //        dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0)

);

volScalarField erosionRate
(
    IOobject
    (
        "erosionRate",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    //dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0.0)
     dimensionedScalar("erosionRate", dimMass/dimVolume/dimTime, 0.0)
);


// ============================================================
// Read fluid properties
// ============================================================
IOdictionary fluidProps
(
    IOobject
    (
        "fluidProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

// Extract constants
dimensionedScalar rhof(fluidProps.lookup("rhof"));

#include "createPhi.H"

pressureReference pressureReference(p, pimple.dict());

mesh.schemes().setFluxRequired(p.name());

autoPtr<viscosityModel> viscosity(viscosityModel::New(mesh));

autoPtr<incompressible::momentumTransportModel> turbulence
(
    incompressible::momentumTransportModel::New(U, phi, viscosity)
);

#include "createMRF.H"
#include "createFvModels.H"
#include "createFvConstraints.H"
