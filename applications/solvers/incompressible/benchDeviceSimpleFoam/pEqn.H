{
    deviceVolScalarField rAU(UEqn.A().ref().reciprocal());
    deviceVolVectorField HbyA(constrainHbyA(rAU*UEqn.H(), devU, devp));
    deviceSurfaceScalarField phiHbyA
    (
        "phiHbyA",
        devicefvc::flux(HbyA)
    );

    adjustPhi(phiHbyA, devU, devp);

    tmp<deviceVolScalarField> rAtU(rAU);

    if (simple.consistent())
    {
        rAtU = tmp<deviceVolScalarField>::New("rAtU", rAU.mesh(), 1.0);

        tmp<deviceVolScalarField> trAUm1 = tmp<deviceVolScalarField>::New("trAUm1", rAU.mesh(), 1.0);
        deviceVolScalarField& rAUm1 = trAUm1.ref();
        rAUm1 /= rAU;
        tmp<deviceVolScalarField> tUEqnH1 = UEqn.H1();
        deviceVolScalarField& UEqnH1 = tUEqnH1.ref();
        tmp<deviceVolScalarField> trAUm1mUEqnH1 = rAUm1 - UEqnH1;
        deviceVolScalarField& rAUm1mUEqnH1 = trAUm1mUEqnH1.ref();
        rAtU.ref() /= rAUm1mUEqnH1; // rAtU = 1.0/(1.0/rAU - UEqn.H1());

        tmp<deviceVolScalarField> tdrAU = rAtU() - rAU;
        deviceVolScalarField& drAU = tdrAU.ref();

        tmp<deviceSurfaceScalarField> tdphiHbyA = devicefvc::interpolate(drAU)*devicefvc::snGrad(devp)*devMesh.magSf();
        deviceSurfaceScalarField& dphiHbyA = tdphiHbyA.ref();
        phiHbyA += dphiHbyA; //  phiHbyA += devicefvc::interpolate(rAtU() - rAU)*devicefvc::snGrad(devp)*devMesh.magSf();

        tmp<deviceVolVectorField> tdrAUGradp = devicefvc::grad(devp)*drAU;
        deviceVolVectorField& drAUGradp = tdrAUGradp.ref();
        HbyA += drAUGradp; //   HbyA -= (rAU - rAtU())*devicefvc::grad(devp);
    }

    // Update the pressure BCs to ensure flux consistency
    constrainPressure(devp, devU, phiHbyA, rAtU());

    // Non-orthogonal pressure corrector loop
    while (simple.correctNonOrthogonal())
    {
        // Pressure corrector
        nvtxRangePushA("P assembly");
        BENCHMARK(time_elapsed,
            deviceFvScalarMatrix pEqn
            (
                devicefvm::laplacian(rAtU(), devp) == devicefvc::div(phiHbyA)
            );
        )
        nvtxRangePop();
        Passembly.push_back(time_elapsed);

        pEqn.setReference(pRefCell, pRefValue);

        nvtxRangePushA("P solve");
        BENCHMARK(time_elapsed,
            pEqn.solve();
        )
        nvtxRangePop();
        Psolve.push_back(time_elapsed);

        if (simple.finalNonOrthogonalIter())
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

