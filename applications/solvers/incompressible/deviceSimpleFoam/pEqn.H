{
    deviceVolScalarField rAU(UEqn.A().ref().reciprocal());
    deviceVolVectorField HbyA(constrainHbyA(rAU*UEqn.H(), devU, devp));
    deviceSurfaceScalarField phiHbyA
    (
        "phiHbyA",
        devicefvc::flux(HbyA)
    );

    adjustPhi(phiHbyA, devU, devp);

    // Update the pressure BCs to ensure flux consistency
    constrainPressure(devp, devU, phiHbyA, rAU);

    // Non-orthogonal pressure corrector loop
    while (simple.correctNonOrthogonal())
    {
        // Pressure corrector
        deviceFvScalarMatrix pEqn
        (
            devicefvm::laplacian(rAU, devp) == devicefvc::div(phiHbyA)
        );

        pEqn.setReference(pRefCell, pRefValue);

        pEqn.solve();

        if (simple.finalNonOrthogonalIter())
        {
            devphi = phiHbyA - pEqn.flux();
        }
    }

    // #include "continuityErrs.H"

    // Explicitly relax pressure for momentum corrector
    devp.relax();

    devU = HbyA - rAU*devicefvc::grad(devp);
    devU.correctBoundaryConditions();
}

