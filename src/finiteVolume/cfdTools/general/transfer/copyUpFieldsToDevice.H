label copyInterval = runTime.controlDict().getOrDefault("copyInterval", 0);
if (copyInterval != 0 && runTime.timeIndex() % copyInterval == 0)
{
    Info << "Copying p and U to cpu (OpenFOAM fields)" << nl;
    devp.copyOut(p);
    devU.copyOut(U);
}

