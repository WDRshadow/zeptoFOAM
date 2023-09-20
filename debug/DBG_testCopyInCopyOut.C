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

    // Initialize fields as a Taylor-Green vortex (2D) on device and copy to host
    taylorGreen_wrapper
    (
        (int)            mesh.nCells(),
        (const double *) GPUMesh.cCentres(),
        (double *)       GPU_p.cellValues(),
        (double *)       GPU_U.cellValues()
    );
    GPU_p.cellValuesCopyOut();
    GPU_U.cellValuesCopyOut();
}
