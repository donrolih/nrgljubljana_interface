.. _temporary:

Temporary files
===============

A solve writes two kinds of files:

- **The run directory** (``NRG_TEMPDIR``): a directory ``nrg_tempdir_XXXXXX`` with the log of the discretization and
  one subdirectory per twist, holding its calculation (``model.m``, ``modeloperators.m``, ``chain.dat``, ``param``,
  ``data``), the logs of the seed and of NRG Ljubljana, and the spectral bins and expectation values it produced. These
  files are small. Under MPI every rank reads the results of all twists, so the run directory must be on a file
  system that all ranks see.
- **The working directory** (``NRG_WORKDIR``): NRG Ljubljana stores the eigenvalues and eigenvectors of the first NRG
  sweep and the density matrices, which the second sweep reads. These files are large and are written and read at
  every step; ``NRG_WORKDIR`` should point to a file system with enough space and bandwidth, such as local or
  global scratch storage. The space needed can be estimated from the memory used at the NRG steps with the largest
  number of retained states, multiplied by a factor of 20-30 (a rough estimate).

Both default to the current directory. The run directory is removed after the results are read, unless the solve
option ``keep_workdir`` is set; its path is given in the error message when a solve fails.
