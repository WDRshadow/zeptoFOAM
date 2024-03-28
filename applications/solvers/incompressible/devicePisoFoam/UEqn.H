// Momentum predictor

deviceFvMatrix<vector> UEqn
(
      devicefvm::ddt<vector>(devU)
    + devicefvm::div<vector>(devphi, devU)
    + deviceTurb->divDevReff(devU)
);

//steady state needs relaxation
//UEqn.relax();

if (piso.momentumPredictor())
{
    solve(UEqn == -devicefvc::grad(devp));
}
