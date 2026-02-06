/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2022 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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

Application
    finespimpleFoam

Description
    Transient solver for incompressible, turbulent flow of Newtonian fluids,
    with scalar transport for coffee fines and mass conservation tracking.

    Turbulence modelling is generic, i.e. laminar, RAS or LES may be selected.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "viscosityModel.H"
#include "incompressibleMomentumTransportModels.H"
#include "pimpleControl.H"
#include "pressureReference.H"
#include "CorrectPhi.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createUfIfPresent.H"

    // --- Coffee fines mass tracking (updated)
    // Initial mass in domain - must reduce across all processors
    scalar localInitialMobileMass = fvc::domainIntegrate(Cmobile).value();
    scalar localInitialDepositedMass = fvc::domainIntegrate(Cdeposited).value();
    
    scalar initialMobileMass = localInitialMobileMass;
    scalar initialDepositedMass = localInitialDepositedMass;
    
    // Reduce for parallel runs
    //reduce(initialMobileMass, sumOp<scalar>());
    //reduce(initialDepositedMass, sumOp<scalar>());
    
    scalar initialTotalMass = initialMobileMass + initialDepositedMass;

    // Global variables for logging
    scalar massConservationErrorGlobal = 0.0;
    scalar extractionYieldGlobal = 0.0;

    // Variables for mass flux tracking
    scalar prevNetMassFlux = 0.0;
    scalar totalNetFlux = 0.0;
    scalar totalFinesOut = 0.0;  // Total fines that left the domain
    scalar prevOutletFinesFlux = 0.0;
    scalar prevTimeValue = runTime.value();  // Track previous time
    bool firstTimeStep = true;  // Track first time step

    // Parallel info
    if (Pstream::parRun())
    {
        Info<< "Running in parallel on " << Pstream::nProcs() << " processors" << endl;
    }
    else
    {
        Info<< "Running in serial mode" << endl;
    }

    Info<< "Initial coffee fines mass in domain:" << nl
        << "    Mobile: " << initialMobileMass << " kg" << nl
        << "    Deposited: " << initialDepositedMass << " kg" << nl
        << "    Total: " << initialTotalMass << " kg" << nl << endl;

    // Check for zero mass
    if (initialTotalMass < SMALL)
    {
        FatalErrorInFunction
            << "Initial total mass is zero or very small: " << initialTotalMass 
            << " kg. Check region field initialization and coffee bed setup."
            << exit(FatalError);
    }

    // After creating fields and before time loop
    Info<< "=== DEBUG: Initial field checks ===" << nl
        << "Min/Max porosity: " << min(porosity).value() << " / " << max(porosity).value() << nl
        << "Min/Max viscosity nu: " << min(viscosity->nu()()).value() << " / " << max(viscosity->nu()()).value() << nl
        << "rhof: " << rhof.value() << nl
        << "Min/Max U: " << min(mag(U)).value() << " / " << max(mag(U)).value() << nl
        << "Min/Max gradU: " << min(mag(fvc::grad(U))).value() << " / " << max(mag(fvc::grad(U))).value() << endl;

    turbulence->validate();

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {
        #include "readDyMControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "CourantNo.H"
            #include "setDeltaT.H"
        }

        fvModels.preUpdateMesh();

        // Update the mesh for topology change, mesh to mesh mapping
        mesh.update();

        runTime++;

        Info<< "Time = " << runTime.userTimeName() << nl << endl;

        // Track if we've done flux calculations this time step
	//        bool fluxesCalculatedThisStep = false;
        scalar currentTimeValue = runTime.value();
        scalar dT = currentTimeValue - prevTimeValue;

        // Track PIMPLE iteration counter
        label pimpleIter = 0;
        label nPimpleCorr = pimple.nCorrPimple();

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            pimpleIter++;  // Increment iteration counter

            if (pimple.firstPimpleIter() || moveMeshOuterCorrectors)
            {
                // Move the mesh
                mesh.move();

                if (mesh.changing())
                {
                    MRF.update();

                    if (correctPhi)
                    {
                        #include "correctPhi.H"
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            fvModels.correct();

            #include "UEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            // Solve coffee fines transport equation
            #include "CEqn.H"
            
            // Update porosity and permeability
            #include "updatePorosityPermeability.H"
            
            // Only calculate fluxes ONCE per time step - on the LAST PIMPLE iteration
            if (pimpleIter == nPimpleCorr)  // This is the last iteration
            {
	      //fluxesCalculatedThisStep = true;
                
                // --- MASS CONSERVATION CALCULATIONS ---
                scalar localCurrentMobileMass = fvc::domainIntegrate(Cmobile).value();
                scalar localCurrentDepositedMass = fvc::domainIntegrate(Cdeposited).value();
                
                scalar currentMobileMass = localCurrentMobileMass;
                scalar currentDepositedMass = localCurrentDepositedMass;
                
                // Reduce for parallel
                //reduce(currentMobileMass, sumOp<scalar>());
                //reduce(currentDepositedMass, sumOp<scalar>());
                
                scalar currentTotalMass = currentMobileMass + currentDepositedMass;

                // Calculate mass flux through ALL boundaries (mobile fines only)
                label outletPatchID = mesh.boundaryMesh().findPatchID("outlet");

                // DEBUG: Check patch names
                if (runTime.timeIndex() <= 3 && Pstream::master())
                {
                    Info<< "=== PATCH DEBUG ===" << nl;
                    forAll(mesh.boundary(), patchi)
                    {
                        Info<< "Patch " << patchi << ": " << mesh.boundary()[patchi].name() 
                            << ", type: " << mesh.boundary()[patchi].type() << endl;
                    }
                    Info<< "Looking for outlet patch, ID = " << outletPatchID << endl;
                }

                // Calculate net flux through ALL boundaries (global sum)
                scalar netMassFlux = 0.0;
                forAll(mesh.boundary(), patchi)
                {
                    if (!mesh.boundary()[patchi].coupled())  // Skip processor boundaries
                    {
                        netMassFlux += gSum(phi.boundaryField()[patchi] * 
                                           Cmobile.boundaryField()[patchi]);
                    }
                }
                //reduce(netMassFlux, sumOp<scalar>());

                // Get outlet flux specifically
                scalar outletFinesFlux = 0.0;
                if (outletPatchID != -1)
                {
                    outletFinesFlux = gSum(phi.boundaryField()[outletPatchID] * 
                                          Cmobile.boundaryField()[outletPatchID]);
                    //reduce(outletFinesFlux, sumOp<scalar>());
                }

                // DEBUG output for first few steps
                if (runTime.timeIndex() <= 5 && Pstream::master())
                {
                    Info<< "=== FLUX DEBUG ===" << nl
                        << "Time step: " << dT << " s" << nl
                        << "Net mass flux (all boundaries): " << netMassFlux << " kg/s" << nl
                        << "Outlet flux: " << outletFinesFlux << " kg/s" << nl
                        << "Previous outlet flux: " << prevOutletFinesFlux << " kg/s" << endl;
                }

                // Time integration of flux using trapezoidal rule
                if (!firstTimeStep && dT > SMALL)
                {
                    // Trapezoidal integration: area = 0.5 * (f_prev + f_curr) * dt
                    
                    // Integrate net flux (all boundaries)
                    totalNetFlux += 0.5 * dT * (prevNetMassFlux + netMassFlux);
                    
                    // Integrate outlet flux (positive outflow only)
                    scalar prevOutletPositive = max(prevOutletFinesFlux, 0.0);
                    scalar currentOutletPositive = max(outletFinesFlux, 0.0);
                    totalFinesOut += 0.5 * dT * (prevOutletPositive + currentOutletPositive);
                }
                else if (firstTimeStep && dT > SMALL)
                {
                    // First step: simple Euler integration
                    totalNetFlux += dT * netMassFlux;
                    totalFinesOut += dT * max(outletFinesFlux, 0.0);
                    firstTimeStep = false;
                }
                
                // Store current values for next time step
                prevNetMassFlux = netMassFlux;
                prevOutletFinesFlux = outletFinesFlux;
                
                // Mass conservation check
                scalar massBalance = currentTotalMass + totalNetFlux;
                massConservationErrorGlobal = (massBalance - initialTotalMass) / (initialTotalMass + SMALL) * 100.0;

                // Calculate extraction yield
                extractionYieldGlobal = (totalFinesOut / initialTotalMass) * 100.0;

                // Mass consistency check
                scalar exitedByBalance = initialTotalMass - currentTotalMass;
                scalar exitedByFlux = totalNetFlux;
                scalar massDiscrepancy = exitedByBalance - exitedByFlux;
                scalar relativeError = massDiscrepancy / (initialTotalMass + SMALL) * 100.0;

                if (runTime.timeIndex() <= 5 && Pstream::master())
                {
                    Info<< "=== MASS CONSISTENCY CHECK ===" << nl
                        << "Initial mass: " << initialTotalMass << " kg" << nl
                        << "Current mass in domain: " << currentTotalMass << " kg" << nl
                        << "Exited (by mass balance): " << exitedByBalance << " kg" << nl
                        << "Exited (by flux tracking): " << exitedByFlux << " kg" << nl
                        << "Difference: " << massDiscrepancy << " kg" << nl
                        << "Relative error: " << relativeError << " %" << nl;
                }
                
                if (mag(relativeError) > 0.1 && Pstream::master())
                {
                    WarningInFunction
                        << "Large mass conservation error: " << relativeError << " %" << nl
                        << "Either flux calculation is wrong, or mass is being created/destroyed." << endl;
                }

                // --- NOW LOGGING (with updated error values) ---
                #include "logOutput.H"

                // Calculate region-averaged properties for coffee bed
                if (runTime.outputTime())
                {
                    // Calculate average porosity and permeability in coffee region
                    scalar localCoffeeVolume = 0.0;
                    scalar localSumPorosity = 0.0;
                    scalar localSumPermeability = 0.0;
                    scalar localSumCdeposited = 0.0;
                    scalar localSumCmobile = 0.0;
                    
                    forAll(mesh.C(), celli)
                    {
                        if (region[celli] == REGION_COFFEE)
                        {
                            localCoffeeVolume += mesh.V()[celli];
                            localSumPorosity += porosity[celli] * mesh.V()[celli];
                            localSumPermeability += permeability[celli] * mesh.V()[celli];
                            localSumCdeposited += Cdeposited[celli] * mesh.V()[celli];
                            localSumCmobile += Cmobile[celli] * mesh.V()[celli];
                        }
                    }
                    
                    // Reduce across all processors
                    scalar coffeeVolume = localCoffeeVolume;
                    scalar sumPorosity = localSumPorosity;
                    scalar sumPermeability = localSumPermeability;
                    scalar sumCdeposited = localSumCdeposited;
                    scalar sumCmobile = localSumCmobile;
                    
                    reduce(coffeeVolume, sumOp<scalar>());
                    reduce(sumPorosity, sumOp<scalar>());
                    reduce(sumPermeability, sumOp<scalar>());
                    reduce(sumCdeposited, sumOp<scalar>());
                    reduce(sumCmobile, sumOp<scalar>());
                    
                    scalar avgPorosity = (coffeeVolume > SMALL) ? sumPorosity / coffeeVolume : 0.0;
                    scalar avgPermeability = (coffeeVolume > SMALL) ? sumPermeability / coffeeVolume : 0.0;
                    scalar avgCdeposited = (coffeeVolume > SMALL) ? sumCdeposited / coffeeVolume : 0.0;
                    scalar avgCmobile = (coffeeVolume > SMALL) ? sumCmobile / coffeeVolume : 0.0;
                    
                    // Only master outputs to avoid duplicate console output
                    if (Pstream::master())
                    {
                        Info<< "Coffee bed averaged properties:" << nl
                            << "    Volume: " << coffeeVolume << " m³" << nl
                            << "    Porosity: " << avgPorosity << nl
                            << "    Permeability: " << avgPermeability << " m²" << nl
                            << "    Deposited fines: " << avgCdeposited << " kg/m³" << nl
                            << "    Mobile fines: " << avgCmobile << " kg/m³" << endl;
                    }
                }
                
                if (pimple.turbCorr())
                {
                    viscosity->correct();
                    turbulence->correct();
                }

                // --- Mass conservation report - only on master processor ---
                if (Pstream::master())
                {
                    Info<< "=== Mass Conservation Report ===" << nl
                        << "Time: " << runTime.userTimeName() << nl
                        << "Fines in domain:" << nl
                        << "    Mobile: " << currentMobileMass << " kg" << nl
                        << "    Deposited: " << currentDepositedMass << " kg" << nl
                        << "    Total: " << currentTotalMass << " kg" << nl
                        << "Fluxes (ALL boundaries):" << nl
                        << "    Net boundary flux this step: " << netMassFlux << " kg/s" << nl
                        << "    Integrated net flux: " << totalNetFlux << " kg" << nl
                        << "    Outlet flux this step: " << outletFinesFlux << " kg/s" << nl
                        << "    Integrated outlet flux: " << totalFinesOut << " kg" << nl
                        << "Mass balance:" << nl
                        << "    Initial total: " << initialTotalMass << " kg" << nl
                        << "    Current + net flux: " << massBalance << " kg" << nl
                        << "    Error: " << massConservationErrorGlobal << " %" << nl
                        << "Extraction (outlet only): " << extractionYieldGlobal << " %" << nl
                        << endl;
                }
            }  // End of flux calculation block

        }  // End of pimple.loop()

        // Update previous time value for next step
        prevTimeValue = currentTimeValue;

        if (runTime.outputTime())
        {
            #include "logOutputTable.H"
        }
        
        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

