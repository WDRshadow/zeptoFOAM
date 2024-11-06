label copyInterval = runTime.controlDict().getOrDefault("copyInterval", 0);
if (copyInterval != 0 && runTime.timeIndex() % copyInterval == 0)
{
    Info << "Copying p U and nut to cpu (OpenFOAM fields)" << nl;

    if(mesh.cache("grad(U)"))
    {
        FatalErrorInFunction << "It is not possible to cache grad(U): "
            << "zeptoFOAM does not update the cache." << exit(FatalError);
    }

    devp.copyOut(p);
    devU.copyOut(U);
    deviceVolScalarField devnut = deviceTurb->nut().cref();
    devnut.copyOut(const_cast<volScalarField&>(turbulence->nut().cref()));
}

