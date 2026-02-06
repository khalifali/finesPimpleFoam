// Solve the Momentum equation with porous media resistance

MRF.correctBoundaryVelocity(U);

// Calculate porous media resistance term
volVectorField porousResistance
(
    IOobject
    (
        "porousResistance",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("porousResistance", dimAcceleration, Zero)
);

// Calculate resistance coefficients based on region
forAll(mesh.C(), celli)
{
    scalar reg = region[celli];
    
    if (reg == REGION_FLUID)
    {
        // No resistance in fluid region
        porousResistance[celli] = vector::zero;
    }
    else if (reg == REGION_PLATE)
    {
        // Plate region: standard Darcy-Forchheimer
        scalar nu = viscosity->nu()().internalField()[celli]; // Fixed
        scalar K = permeability[celli];
        scalar eps = porosity[celli];
        
        if (K > SMALL && eps > SMALL)
        {
            scalar Umag = mag(U[celli]);
            
            // Darcy term (viscous)
            scalar darcyTerm = nu / K;
            
            // Forchheimer term (inertial) - fixed sqrt
            scalar forchTerm = cF_plate.value() / ::sqrt(K); // Use global sqrt
            
            porousResistance[celli] = -(darcyTerm + forchTerm * Umag) * U[celli];
        }
        else
        {
            porousResistance[celli] = -1.0e12 * U[celli]; // Very high resistance
        }
    }
    else if (reg == REGION_COFFEE)
    {
        // Coffee region: Ergun equation
        scalar nu = viscosity->nu()().internalField()[celli]; // Fixed
        scalar eps = porosity[celli];
        
        if (eps > SMALL && eps < 1.0 - SMALL)
        {
            scalar Umag = mag(U[celli]);
            scalar dp_eff = dp.value(); // Effective particle diameter
            
            // Ergun equation coefficients
            scalar A = 150.0 * nu * (1.0 - eps)*(1.0 - eps) / (dp_eff * dp_eff * eps * eps * eps);
            scalar B = 1.75 * (1.0 - eps) * rhof.value() / (dp_eff * eps * eps * eps);
            
            porousResistance[celli] = -(A + B * Umag) * U[celli];
        }
        else
        {
            porousResistance[celli] = -1.0e12 * U[celli]; // Very high resistance
        }
    }
}

tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(U) + fvm::div(phi, U)
  + MRF.DDt(U)
  + turbulence->divDevSigma(U)
 ==
    fvModels.source(U)
     + porousResistance  // Add porous media resistance
);
fvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

fvConstraints.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve(UEqn == -fvc::grad(p));

    fvConstraints.constrain(U);
}

