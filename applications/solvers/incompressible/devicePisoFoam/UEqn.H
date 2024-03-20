// Momentum predictor

deviceFvMatrix<deviceField, vector> UEqn
(
      devicefvm::ddt<deviceField, vector>(devU)
    + devicefvm::div<deviceField, vector>(devphi, devU)
    + deviceTurb->divDevReff(devU)
);

//steady state needs relaxation
//UEqn.relax();

if (piso.momentumPredictor())
{
    solve(UEqn == -devicefvc::grad(devp));
}
