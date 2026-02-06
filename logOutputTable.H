// Table file output for coffee extraction simulation (configurable separator)
{
    // Only write at outputTime intervals
    if (runTime.outputTime())
    {
        // Choose separator: '\t' for TSV, ',' for CSV
        const char separator = '\t';  // TSV format
        const word tsvFileName = "coffeeExtractionData.tsv";
      
        // Calculate ALL values with proper reduction
        // 1. Flow rate
        scalar flowRate = 0.0;
        label outletPatchID = mesh.boundaryMesh().findPatchID("outlet");
        if (outletPatchID != -1)
        {
            const surfaceScalarField::Boundary& phiBf = phi.boundaryField();
            flowRate = gSum(phiBf[outletPatchID]);
        }
        // gSum already does parallel reduction for boundary fields
        // NO reduce() needed here
        
        // 2. Coffee region averages - need manual parallel reduction
        scalar coffeeVolume = 0.0;
        scalar sumPorosity = 0.0;
        scalar sumPermeability = 0.0;
        
        forAll(mesh.C(), celli)
        {
            if (region[celli] == REGION_COFFEE)
            {
                scalar cellVol = mesh.V()[celli];
                coffeeVolume += cellVol;
                sumPorosity += porosity[celli] * cellVol;
                sumPermeability += permeability[celli] * cellVol;
            }
        }
        // Manual accumulations need reduce()
        reduce(coffeeVolume, sumOp<scalar>());
        reduce(sumPorosity, sumOp<scalar>());
        reduce(sumPermeability, sumOp<scalar>());
        
        scalar avgPorosity = (coffeeVolume > SMALL) ? sumPorosity / coffeeVolume : 0.0;
        scalar avgPermeability = (coffeeVolume > SMALL) ? sumPermeability / coffeeVolume : 0.0;
        
        // 3. Fines masses - fvc::domainIntegrate already does parallel reduction
        scalar finesInSystem = fvc::domainIntegrate(C).value();
        // NO reduce() needed - fvc::domainIntegrate is already parallel
        
        // FIXED: Use totalFinesOut instead of totalNetFlux
        scalar finesExited = totalFinesOut; 
        // totalFinesOut should already be globally consistent from main solver
        
        // 4. Deposition/erosion rates
        scalar totalDepositionRate = 0.0;
        scalar totalErosionRate = 0.0;
        
        if (mesh.foundObject<volScalarField>("depositionRate") && 
            mesh.foundObject<volScalarField>("erosionRate"))
        {
            const volScalarField& depRate = mesh.lookupObject<volScalarField>("depositionRate");
            const volScalarField& eroRate = mesh.lookupObject<volScalarField>("erosionRate");
            
            // fvc::domainIntegrate already does parallel reduction
            totalDepositionRate = fvc::domainIntegrate(depRate).value();
            totalErosionRate = fvc::domainIntegrate(eroRate).value();
            
            // NO reduce() needed here
        }
        
        // 5. Mass error - recalculate to ensure consistency
        scalar currentMobileMass = fvc::domainIntegrate(Cmobile).value();
        scalar currentDepositedMass = fvc::domainIntegrate(Cdeposited).value();
        // NO reduce() needed - fvc::domainIntegrate is already parallel
        
        scalar currentTotalMass = currentMobileMass + currentDepositedMass;
        
        // Calculate mass error directly
        // FIXED: Now using correct finesExited (totalFinesOut)
        scalar massError = ((currentTotalMass + finesExited) - initialTotalMass) 
                          / (initialTotalMass + SMALL) * 100.0;
        
        // 6. ONLY master writes to file
        if (Pstream::master())
        {
            static bool headerWritten = false;
            
            // Determine the output path
            fileName outputPath;
            if (Pstream::parRun())
            {
                // In parallel, write to case root directory (not processor directory)
                outputPath = runTime.rootPath()/runTime.globalCaseName()/tsvFileName;
            }
            else
            {
                // In serial, use the standard path
                outputPath = runTime.path()/tsvFileName;
            }
            
            OFstream tableFile
            (
                outputPath,
                IOstream::ASCII,
                IOstream::currentVersion,
                IOstream::UNCOMPRESSED,
                true  // append
            );
            
            if (!headerWritten)
            {
                tableFile << "Time[s]" << separator
                          << "FlowRate[m3/s]" << separator
                          << "FinesInSystem[kg]" << separator
                          << "FinesExited[kg]" << separator
                          << "InitialMass[kg]" << separator
                          << "AvgPorosity" << separator
                          << "AvgPermeability[m2]" << separator
                          << "MassBalanceError[%]" << separator
                          << "TotalDepositionRate[kg/s]" << separator
                          << "TotalErosionRate[kg/s]"
                          << endl;
                headerWritten = true;
            }
            
            // Write the data
            tableFile << runTime.value() << separator
                      << flowRate << separator
                      << finesInSystem << separator
                      << finesExited << separator
                      << initialTotalMass << separator
                      << avgPorosity << separator
                      << avgPermeability << separator
                      << massError << separator
                      << totalDepositionRate << separator
                      << totalErosionRate << endl;
            
            Info<< "TSV: t=" << runTime.value() << " s"
                << ", Flow=" << flowRate << " m³/s"
                << ", InSystem=" << finesInSystem << " kg"
                << ", Exited=" << finesExited << " kg"
                << ", Error=" << massError << " %"
                << ", DepRate=" << totalDepositionRate << " kg/s"
                << ", EroRate=" << totalErosionRate << " kg/s" << endl;
        }
    }
}
