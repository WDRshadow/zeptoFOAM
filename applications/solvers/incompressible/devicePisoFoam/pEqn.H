deviceVolumeField<scalar> rAU(UEqn.A().ref().reciprocal());
deviceVolumeField<vector> HbyA(constrainHbyA(rAU*UEqn.H(), devU, devp));
deviceSurfaceField<scalar> phiHbyA
(
    "phiHbyA",
    devicefvc::flux(HbyA)
  // + fvc::interpolate(rAU)*fvc::ddtCorr(U, phi)
);

adjustPhi(phiHbyA, devU, devp);

// Update the pressure BCs to ensure flux consistency
constrainPressure(devp, devU, phiHbyA, rAU);

// Non-orthogonal pressure corrector loop
while (piso.correctNonOrthogonal())
{
    // Pressure corrector
    deviceFvMatrix<scalar> pEqn
    (
        devicefvm::laplacian<scalar, scalar>(rAU, devp) == devicefvc::div(phiHbyA)
    );

    pEqn.setReference(pRefCell, pRefValue);

    pEqn.solve(p.select(piso.finalInnerIter()));

    if (piso.finalNonOrthogonalIter())
    {
        devphi = phiHbyA - pEqn.flux();
    }
}

// #include "continuityErrs.H"

devU = HbyA - rAU*devicefvc::grad(devp);
devU.correctBoundaryConditions();
