// Momentum predictor

deviceFvVectorMatrix UEqn
(
      devicefvm::div(devphi, devU)
    + deviceTurb->divDevReff(devU)
);

UEqn.relax();

if (simple.momentumPredictor())
{
    solve(UEqn == -devicefvc::grad(devp));    
}
