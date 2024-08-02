// Momentum predictor

tmp<deviceFvVectorMatrix> tUEqn
(
      devicefvm::div(devphi, devU)
    + deviceTurb->divDevReff(devU)
);

deviceFvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

if (pimple.momentumPredictor())
{
    solve(UEqn == -devicefvc::grad(devp));    
}
