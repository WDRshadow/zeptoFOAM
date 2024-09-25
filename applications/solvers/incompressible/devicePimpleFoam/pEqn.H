{
    deviceVolScalarField rAU(UEqn.A().ref().reciprocal());
    deviceVolVectorField HbyA(constrainHbyA(rAU*UEqn.H(), devU, devp));
    deviceSurfaceScalarField phiHbyA
    (
        "phiHbyA",
        devicefvc::flux(HbyA)
    );

    if (pimple.ddtCorr())
    {
        phiHbyA += devicefvc::interpolate(rAU)*devicefvc::ddtCorr(devU, devphi);
    }

    adjustPhi(phiHbyA, devU, devp);

    tmp<deviceVolScalarField> rAtU(rAU);

    if (pimple.consistent())
    {
        rAtU = tmp<deviceVolScalarField>::New("rAtU", rAU.mesh(), 1.0);

        tmp<deviceVolScalarField> trAUm1 = tmp<deviceVolScalarField>::New("trAUm1", rAU.mesh(), 1.0);
        deviceVolScalarField& rAUm1 = trAUm1.ref();
        rAUm1 /= rAU;
        tmp<deviceVolScalarField> tUEqnH1 = UEqn.H1();
        deviceVolScalarField& UEqnH1 = tUEqnH1.ref();
        tmp<deviceVolScalarField> trAUm1mUEqnH1 = rAUm1 - UEqnH1;
        deviceVolScalarField& rAUm1mUEqnH1 = trAUm1mUEqnH1.ref();
        tmp<deviceVolScalarField> trAUm101 = tmp<deviceVolScalarField>::New("trAUm101", rAU.mesh(), 0.1);
        deviceVolScalarField& rAUm101 = trAUm101.ref();
        rAUm101 /= rAU;
        tmp<deviceField<scalar>> trAUm1mUEqnH1i = max(rAUm1mUEqnH1.internalField(), rAUm101.internalField());
        rAUm1mUEqnH1.internalField() = trAUm1mUEqnH1i.cref();
        for (label patchi = 0; patchi < rAUm1mUEqnH1.boundaryField().numPatches(); ++patchi)
        {
            tmp<deviceField<scalar>> trAUm1mUEqnH1p = max(rAUm1mUEqnH1.boundaryField()[patchi], rAUm101.boundaryField()[patchi]);
            rAUm1mUEqnH1.boundaryField()[patchi] = trAUm1mUEqnH1p.cref();
        }
        rAtU.ref() /= rAUm1mUEqnH1; // rAtU = 1.0/max(1.0/rAU - UEqn.H1(), 0.1/rAU);

        tmp<deviceVolScalarField> tdrAU = rAtU() - rAU;
        deviceVolScalarField& drAU = tdrAU.ref();

        tmp<deviceSurfaceScalarField> tdphiHbyA = devicefvc::interpolate(drAU)*devicefvc::snGrad(devp)*devMesh.magSf();
        deviceSurfaceScalarField& dphiHbyA = tdphiHbyA.ref();
        phiHbyA += dphiHbyA; //  phiHbyA += devicefvc::interpolate(rAtU() - rAU)*devicefvc::snGrad(devp)*devMesh.magSf();

        tmp<deviceVolVectorField> tdrAUGradp = devicefvc::grad(devp)*drAU;
        deviceVolVectorField& drAUGradp = tdrAUGradp.ref();
        HbyA += drAUGradp; //   HbyA -= (rAU - rAtU())*devicefvc::grad(devp);
    }

    if (pimple.nCorrPISO() <= 1)
    {
        tUEqn.clear();
    }

    // Update the pressure BCs to ensure flux consistency
    constrainPressure(devp, devU, phiHbyA, rAtU());

    // Non-orthogonal pressure corrector loop
    while (pimple.correctNonOrthogonal())
    {
        // Pressure corrector
        deviceFvScalarMatrix pEqn
        (
            devicefvm::laplacian(rAtU(), devp) == devicefvc::div(phiHbyA)
        );

        pEqn.setReference(pRefCell, pRefValue);

        pEqn.solve(p.select(pimple.finalInnerIter()));

        if (pimple.finalNonOrthogonalIter())
        {
            devphi = phiHbyA - pEqn.flux();
        }
    }

    // #include "continuityErrs.H"

    // Explicitly relax pressure for momentum corrector
    devp.relax();

    devU = HbyA - rAtU()*devicefvc::grad(devp);
    devU.correctBoundaryConditions();
}

