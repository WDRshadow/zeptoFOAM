testCopy = true;

if (testCopy)
{
    // Initialize fields as null on host and copy to device
    for ( int ii = 0; ii < mesh.nCells(); ii++ )
    {
        U.data()[ii][0] = 0.0;
        U.data()[ii][1] = 0.0;
        U.data()[ii][2] = 0.0;
        p.data()[ii]    = 0.0;
    }
    GPU_p.cellValuesCopyIn();
    GPU_U.cellValuesCopyIn();

#ifdef HAVE_CUDA
    // Initialize fields as a Taylor-Green vortex (2D) on device and copy to host
    taylorGreen_wrapper
    (
        (int)            mesh.nCells(),
        (const double *) GPUMesh.cCentres(),
        (double *)       GPU_p.cellValues(),
        (double *)       GPU_U.cellValues()
    );
#else
    const double om = 62.8318530717958623199592693708837032318115234375; // (2 * pi / 0.1)
    double xx, yy;
    double* x = (double *) GPUMesh.cCentres();
    double* p = (double *) GPU_p.cellValues();
    double* U = (double *) GPU_U.cellValues();
    for ( int ii = 0; ii < mesh.nCells(); ii++ )
    {
        xx = x[3*ii+0];
        yy = x[3*ii+1];
        U[3*ii]   =   Foam::cos(om * xx) * Foam::sin(om * yy);
        U[3*ii+1] = - Foam::sin(om * xx) * Foam::cos(om * yy);
        U[3*ii+2] =   0.0;
        p[ii]    = - 0.25 * (Foam::cos(2.0 * om * xx) + Foam::cos(2.0 * om * yy));
    }
#endif
    GPU_p.cellValuesCopyOut();
    GPU_U.cellValuesCopyOut();

}
