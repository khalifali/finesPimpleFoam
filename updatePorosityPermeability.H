// Replace the entire file with this parallel-safe version:
#ifndef updatePorosityPermeability_H
#define updatePorosityPermeability_H

// Get or create maxPorosity field
volScalarField& maxPorosity = mesh.lookupObjectRef<volScalarField>("maxPorosity");

// Get or create dp_eff field  
volScalarField& dp_eff = mesh.lookupObjectRef<volScalarField>("dp_eff");

// Update porosity and permeability
forAll(mesh.C(), celli)
{
    if (region[celli] == REGION_COFFEE)
    {
        // Volume occupied by deposited fines
        scalar depositedVolume = Cdeposited[celli] * mesh.V()[celli] / rhoFines.value();
        scalar mobileVolume = Cmobile[celli] * mesh.V()[celli] / rhoFines.value();
        
        // Porosity reduction
        porosity[celli] = maxPorosity[celli] 
                        - depositedVolume / mesh.V()[celli] 
                        - swellCoeff.value() * mobileVolume / mesh.V()[celli];
        
        // Ensure physical bounds
        porosity[celli] = max(min(porosity[celli], maxPorosity[celli]), 0.01);
        
        // Update effective particle diameter
        scalar finesFraction = Cdeposited[celli] / 
                              (Cdeposited[celli] + rhoCoffee.value() * (1.0 - initialPorosity.value()));
        
        dp_eff[celli] = dp.value() * (1.0 - finesFraction * 0.1);
        
        // Update permeability
        if (porosity[celli] > 0.01)
        {
            scalar eps = porosity[celli];
            scalar eps0 = initialPorosity.value();
            
            scalar tortuosity = Foam::pow((1.0 - eps0)/(1.0 - eps), 0.5);
            scalar specificSurface = 6.0 * (1.0 - eps) / (dp_eff[celli] * eps);
            
            permeability[celli] = Foam::pow(eps, 3) / 
                                 (Foam::pow(tortuosity, 2) * Foam::pow(specificSurface, 2) * 5.0);
        }
        else
        {
            permeability[celli] = 1.0e-20;
        }
    }
    else if (region[celli] == REGION_PLATE)
    {
        porosity[celli] = platePorosity.value();
        permeability[celli] = platePermeability.value();
        dp_eff[celli] = dp.value();
    }
    else
    {
        porosity[celli] = 1.0;
        permeability[celli] = 1.0;
        dp_eff[celli] = dp.value();
    }
}

// Ensure fields are consistent across processors
porosity.correctBoundaryConditions();
permeability.correctBoundaryConditions();
dp_eff.correctBoundaryConditions();

#endif

