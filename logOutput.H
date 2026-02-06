// Log output for coffee extraction simulation
{
    // Only log at outputTime or every N steps (optional)
    bool doLogging = runTime.outputTime();
    
    if (doLogging)
    {
        // Find outlet patch
        label outletPatchID = mesh.boundaryMesh().findPatchID("outlet");
        
        scalar flowRate = 0.0;
        
        if (outletPatchID != -1)
        {
            const surfaceScalarField::Boundary& phiBf = phi.boundaryField();
            flowRate = gSum(phiBf[outletPatchID]);
        }
        
        // REDUCE flowRate across processors
        //reduce(flowRate, sumOp<scalar>());
        
        // Calculate coffee bed volume-averaged properties
        scalar coffeeVolume = 0.0;
        scalar sumPorosity = 0.0;
        scalar sumPermeability = 0.0;
        scalar sumCdeposited = 0.0;
        scalar sumCmobile = 0.0;
        
        // For min/max in coffee region only
        scalar minCmobile = GREAT;
        scalar maxCmobile = -GREAT;
        scalar minCdeposited = GREAT;
        scalar maxCdeposited = -GREAT;
        
        forAll(mesh.C(), celli)
        {
            if (region[celli] == REGION_COFFEE)
            {
                scalar cellVol = mesh.V()[celli];
                coffeeVolume += cellVol;
                sumPorosity += porosity[celli] * cellVol;
                sumPermeability += permeability[celli] * cellVol;
                sumCdeposited += Cdeposited[celli] * cellVol;
                sumCmobile += Cmobile[celli] * cellVol;
                
                // Track min/max in coffee region
                minCmobile = min(minCmobile, Cmobile[celli]);
                maxCmobile = max(maxCmobile, Cmobile[celli]);
                minCdeposited = min(minCdeposited, Cdeposited[celli]);
                maxCdeposited = max(maxCdeposited, Cdeposited[celli]);
            }
        }
        
        // REDUCE all sums across processors
        reduce(coffeeVolume, sumOp<scalar>());
        reduce(sumPorosity, sumOp<scalar>());
        reduce(sumPermeability, sumOp<scalar>());
        reduce(sumCdeposited, sumOp<scalar>());
        reduce(sumCmobile, sumOp<scalar>());
        reduce(minCmobile, minOp<scalar>());
        reduce(maxCmobile, maxOp<scalar>());
        reduce(minCdeposited, minOp<scalar>());
        reduce(maxCdeposited, maxOp<scalar>());
        
        scalar avgPorosity = (coffeeVolume > SMALL) ? sumPorosity / coffeeVolume : 0.0;
        scalar avgPermeability = (coffeeVolume > SMALL) ? sumPermeability / coffeeVolume : 0.0;
        scalar avgCdeposited = (coffeeVolume > SMALL) ? sumCdeposited / coffeeVolume : 0.0;
        scalar avgCmobile = (coffeeVolume > SMALL) ? sumCmobile / coffeeVolume : 0.0;
        
        // Calculate total fines mass - WITH REDUCTION
        scalar currentMobileMass = fvc::domainIntegrate(Cmobile).value();
        scalar currentDepositedMass = fvc::domainIntegrate(Cdeposited).value();
        //reduce(currentMobileMass, sumOp<scalar>());
        //reduce(currentDepositedMass, sumOp<scalar>());
        scalar currentTotalMass = currentMobileMass + currentDepositedMass;
        
        scalar finesExited = totalFinesOut;  // From mass conservation tracking
        reduce(finesExited, sumOp<scalar>());
        
        // Calculate percentages relative to initial values
        scalar mobileMassPercent = (initialMobileMass > SMALL) ? 
            (currentMobileMass / initialMobileMass * 100.0) : 0.0;
        scalar depositedMassPercent = (initialDepositedMass > SMALL) ? 
            (currentDepositedMass / initialDepositedMass * 100.0) : 0.0;
        
        // Calculate extraction percentage
        scalar extractionPercent = (initialTotalMass > SMALL) ?
            (finesExited / initialTotalMass * 100.0) : 0.0;
        
        // Calculate mass percentages in system
        scalar mobileMassPercentage = (currentTotalMass > SMALL) ? 
            (currentMobileMass / currentTotalMass * 100.0) : 0.0;
        scalar depositedMassPercentage = (currentTotalMass > SMALL) ? 
            (currentDepositedMass / currentTotalMass * 100.0) : 0.0;
        
        // Calculate deposition/erosion indicator
        scalar deIndicator = 0.0;
        if (mesh.foundObject<volScalarField>("depositionRate") && 
            mesh.foundObject<volScalarField>("erosionRate"))
        {
            const volScalarField& depRate = mesh.lookupObject<volScalarField>("depositionRate");
            const volScalarField& eroRate = mesh.lookupObject<volScalarField>("erosionRate");
            
            scalar totalDep = fvc::domainIntegrate(depRate).value();
            scalar totalEro = fvc::domainIntegrate(eroRate).value();
            
	    //            reduce(totalDep, sumOp<scalar>());
            //reduce(totalEro, sumOp<scalar>());
            
            if (totalEro > SMALL)
            {
                deIndicator = totalDep / totalEro;
            }
            else if (totalDep > SMALL)
            {
                deIndicator = 1000.0;  // Large number indicating pure deposition
            }
        }
        
        // Determine dominance
        word deDominance = "unknown";
        if (deIndicator > 2.0) deDominance = "DEPOSITION DOMINANT";
        else if (deIndicator > 0.5) deDominance = "mostly deposition";
        else if (deIndicator > 0.2) deDominance = "balanced";
        else if (deIndicator > 0.0) deDominance = "mostly erosion";
        else deDominance = "EROSION DOMINANT";
        
        // Reduce massConservationErrorGlobal for output
        scalar massError = massConservationErrorGlobal;
        reduce(massError, sumOp<scalar>());
        
        // Only master processor outputs to avoid duplicate logs
        if (Pstream::master())
        {
            Info<< "=== Coffee Extraction Monitor ===" << nl
                << "Time: " << runTime.userTimeName() 
                << " (" << runTime.value() << " s)" << nl
                << "Flow rate: " << flowRate << " m³/s" << nl
                << nl
                << "Fines Mass Tracking:" << nl
                << "  In system: " << currentTotalMass << " kg" << nl
                << "  Exited system: " << finesExited << " kg" << nl
                << "  Initial total: " << initialTotalMass << " kg" << nl
                << "  Extraction: " << extractionPercent << " %" << nl
                << nl
                << "Fines Distribution:" << nl
                << "  Mobile: " << currentMobileMass << " kg"
                << " (" << mobileMassPercent << "% of initial, "
                << mobileMassPercentage << "% in system)" << nl
                << "  Deposited: " << currentDepositedMass << " kg"
                << " (" << depositedMassPercent << "% of initial, "
                << depositedMassPercentage << "% in system)" << nl
                << nl
                << "Coffee Bed (region " << REGION_COFFEE << "):" << nl
                << "  Volume: " << coffeeVolume << " m³" << nl
                << "  Avg porosity: " << avgPorosity << nl
                << "  Avg permeability: " << avgPermeability << " m²" << nl
                << "  Mobile fines conc.: " << avgCmobile << " kg/m³"
                << " [" << minCmobile << " - " << maxCmobile << "]" << nl
                << "  Deposited fines conc.: " << avgCdeposited << " kg/m³"
                << " [" << minCdeposited << " - " << maxCdeposited << "]" << nl
                << nl
                << "Process Indicators:" << nl
                << "  Deposition/Erosion ratio: " << deIndicator 
                << " (" << deDominance << ")" << nl
                << "  Mass balance error: " << massError << " %" << nl
                << "=================================" << endl;
        }
    }
}
