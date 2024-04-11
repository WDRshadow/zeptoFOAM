// Momentum predictor

deviceFvMatrix<vector> UEqn
(
      devicefvm::ddt(devU)
    + devicefvm::div(devphi, devU)
    + deviceTurb->divDevReff(devU)
);

if (piso.momentumPredictor())
{
    solve(UEqn == -devicefvc::grad(devp));
}
