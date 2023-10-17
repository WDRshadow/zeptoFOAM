bool dumpBoundaryData = true;
dumpFields = false;

if (dumpBoundaryData)
{

    // Output mesh boundary data
    Info << nl << "Boundary patch names:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().names().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << mesh.boundaryMesh().names()[ii] << nl;
    Info << nl << "Boundary patch types:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().types().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << mesh.boundaryMesh().types()[ii] << nl;
    Info << nl << "Boundary patch patch starting cells:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().patchStarts().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << *(mesh.boundaryMesh().patchStarts().cdata()+ii) << nl;
    Info << nl << "Boundary patch patch cell ranges:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().patchRanges().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << mesh.boundaryMesh().patchRanges()[ii].begin_value() << " to "
                                         << mesh.boundaryMesh().patchRanges()[ii].end_value()   << nl;
    // Info << "Boundary patch patch group names:" << nl;
    // Info << mesh.boundaryMesh().groupNames() << nl << nl;

    // Info << nl << "Copying boundary information..." << nl << nl;
    // deviceBoundaryMesh GPU_boundaryMesh( mesh );
    // deviceBoundaryMesh& GPU_boundaryMesh = (deviceBoundaryMesh&) GPUMesh.boundaryMesh();
    Info << nl << "Already copied boundary information..." << nl << nl;
    for (int ii = 0; ii < GPUMesh.boundaryMesh().size(); ii++)
        Info << GPUMesh.boundaryMesh()[ii].name()  << "; " << GPUMesh.boundaryMesh()[ii].type() << "; (" <<
                GPUMesh.boundaryMesh()[ii].begin() << ", " << GPUMesh.boundaryMesh()[ii].end()  << ")"   << nl;

    Info << nl << nl;

    Info << "Boundary types for pressure: " << nl;
    for (int ii = 0; ii < p.boundaryFieldRef().size(); ii++)
    {
        Info << "\t" << ii << " \"" << p.boundaryFieldRef()[ii].type() << "\" \"" << p.boundaryFieldRef()[ii].patch().name() <<  "\"" << nl;
        if (dumpFields)
        {
            for (int jj = 1; jj < p.boundaryFieldRef()[ii].size(); jj++)
            {
                Info << "\t\t" << jj << ": " << *(p.boundaryFieldRef()[ii].data()+jj) << "; " << "" << nl;
            }
        }
    }
    Info << nl;
    Info << "Boundary types for velocity: " << nl;
    for (int ii = 0; ii < U.boundaryFieldRef().size(); ii++)
    {
        Info << "\t" << ii << " \"" << U.boundaryFieldRef()[ii].type() << "\" \"" << U.boundaryFieldRef()[ii].patch().name() <<  "\"" << nl;
        if (dumpFields)
        {
            for (int jj = 0; jj < U.boundaryFieldRef()[ii].size(); jj++)
            {
                Info << "\t\t" << jj << ": " << *(U.boundaryFieldRef()[ii].data()+jj) << "; " << "" << nl;
            }
        }
    }
    Info << nl;
    Info << "Boundary types for phi: " << nl;
    for (int ii = 0; ii < phi.boundaryFieldRef().size(); ii++)
    {
        Info << "\t" << ii << " \"" << phi.boundaryFieldRef()[ii].type() << "\" \"" << phi.boundaryFieldRef()[ii].patch().name() <<  "\"" << nl;
        if (dumpFields)
        {
            for (int jj = 0; jj < phi.boundaryFieldRef()[ii].size(); jj++)
            {
                Info << "\t\t" << jj << ": " << *(phi.boundaryFieldRef()[ii].data()+jj) << "; " << "" << nl;
            }
        }
    }
    Info << nl;
    Info << "Boundary types for nu: " << nl;
    for (int ii = 0; ii < nu.boundaryFieldRef().size(); ii++)
    {
        Info << "\t" << ii << " \"" << nu.boundaryFieldRef()[ii].type() << "\" \"" << nu.boundaryFieldRef()[ii].patch().name() <<  "\"" << nl;
        if (dumpFields)
        {
            for (int jj = 0; jj < nu.boundaryFieldRef()[ii].size(); jj++)
            {
                Info << "\t\t" << jj << ": " << *(nu.boundaryFieldRef()[ii].data()+jj) << "; " << "" << nl;
            }
        }
    }

    Info << nl;

}
