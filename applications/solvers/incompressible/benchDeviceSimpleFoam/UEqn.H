// Momentum predictor

nvtxRangePushA("U assembly");
BENCHMARK(time_elapsed,
    deviceFvVectorMatrix UEqn
    (
          devicefvm::div(devphi, devU)
        + deviceTurb->divDevReff(devU)
    );
)
nvtxRangePop();
Uassembly.push_back(time_elapsed);

UEqn.relax();

if (simple.momentumPredictor())
{
    nvtxRangePushA("U solve");
    BENCHMARK(time_elapsed,
        auto UpredMatrix =(UEqn == -devicefvc::grad(devp));
    )
    Upred.push_back(time_elapsed);

    BENCHMARK(time_elapsed,
        solve(UpredMatrix);
    )
    nvtxRangePop();
    Usolve.push_back(time_elapsed);
}
