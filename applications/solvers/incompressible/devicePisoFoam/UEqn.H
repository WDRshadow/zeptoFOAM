// Momentum predictor

deviceFvVectorMatrix UEqn
(
      devicefvm::ddt(devU)
    + devicefvm::div(devphi, devU)
    + deviceTurb->divDevReff(devU)
);

UEqn.relax();

if (piso.momentumPredictor())
{
    solve(UEqn == -devicefvc::grad(devp));
}
