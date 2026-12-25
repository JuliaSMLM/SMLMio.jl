# SMLMio

SMLMio provides the lab's SMLM file formats: SMITE `.mat` I/O, and readers for the HDF5 raw camera
files of the lab's microscopes (MIC) and of the smart microscope (SMART).
It holds SMLMData 0.7.1's SMITE code with its bugs fixed (see CHANGELOG.md); shared data types
live in SMLMCore. From 0.7.2, SMLMData loads both packages and re-exports the names 0.7.1 had (the SMITE
functions, not the MIC and SMART readers).

SMITE stores X, Y, X_SE, Y_SE in pixels, (1, 1) the camera's corner and (1.5, 1.5) the center of the
top-left pixel (its fit's convention); SMLMio's positions are microns from the camera's corner.

## Tests

Run from the package root:

```bash
GROUP=Core julia --project -e 'using Pkg; Pkg.test()'
GROUP=QA julia --project -e 'using Pkg; Pkg.test()'
```

Record all declared test groups and the strict docs build from a clean, pushed checkout:

```bash
julia /home/kalidke/julia_shared_dev/kalidke/admiral/conventions/templates/package/record_tests.jl
```
