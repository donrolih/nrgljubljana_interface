(changelog)=

# Changelog

## Unreleased

The interface calls NRG Ljubljana in process, through its workflow library, instead of the scripts and the
command-line tools of a template. The impurity problem is a model written in the language of NRG Ljubljana's
`nrginit++`; the templates are removed (the last commit with them is tagged `templates-final`). A DMFT layer
(causality, self-energy, lattices, mixing, chemical potential, convergence and a loop driver) is added in C++, with
Python bindings. The most notable changes are:

### Breaking changes
* `model=` takes a shipped model (`SIAM`, `2orb-UJ`, `Holstein`), a directory with a `model.m`, or the path of a
  `model.m`; `templatedir` and `NRGIF_TEMPLATE_DIR` are not read, `modeldir` and `NRGIF_MODEL_DIR` replace them
* The construction fields `ops`, `specs`, `specd`, `spect`, `specq`, `specot`, `specchit`, `specv3`, `polarized`,
  `pol2x2`, `rungs` and `params` are removed: what a solve needs is derived from the model and the symmetry type
* No `gf_struct` at construction: the block structure follows from the model and the symmetry type
  (`S.gf_struct`); `block_names` renames blocks
* The templates `CLEAN` and `2orb-UJt` are gone; `Holstein/Nph=10` is `Holstein`, with the phonon cutoff as the
  model parameter `Nph`
* Every parameter a model uses must be given in `model_parameters`; a missing one is named in the error
* In a DMFT loop the impurity level comes through the solve parameter `h_loc` (the loop sets it to the on-site
  energy minus μ), so loop scripts pass the model's level as 0 (`"eps1": 0`)
* The expectation values of the Hartree term of Σ are `SigmaHartree_<component>` and
  `SigmaHartree_<component>_<component>` with its `_im` part for an off-diagonal element, instead of `SigmaHartree`;
  a component is the orbital (`d`, `d1`), with `_u` or `_d` in QSZ and U1 and `c` for a hole (`SigmaHartree_d_u`,
  `SigmaHartree_d1_u_d2_u`, `SigmaHartree_d_dc`)
* `A_w` and `C_w` are the Hermitian spectral matrices -(X - X†)/(2πi) of G and I: unchanged on the diagonal and for a
  real symmetric G, and the spectral density of each element for a complex block; `B_l_w` and `B_r_w` stay
  -Im F / π per element
* A solver, result or checkpoint stored before this release is refused when read

### Solver
* No Mathematica, Perl or external NRG Ljubljana executables at run time; NRG Ljubljana is built with the
  interface (CPM), with all symmetry types
* Solve options next to the solve parameters (`correlators`, `fdm`, `broaden`, `keep_bins`, `energies`, `z`,
  `keep_workdir`); `S.last_result()` holds the raw data of each twist and the averages, and can be stored in HDF5
  (`without_bins()` for a smaller file)
* `broaden(result, ...)` and `S.broaden(...)` broaden stored bins again with other parameters
* `S.discretize`, `S.solve_chain` and `S.process`: the steps of a solve as separate calls, so that a chain or a
  twist can be solved in another process; any twist value `z`
* `h_loc`: a one-body term per block, from outside the model (complex terms give a complex run)
* Models with several impurity orbitals, also side-coupled ones; G, F_l, F_r, I and Σ of every block element,
  chi_NN of every pair of orbitals and chi_SS (all symmetry types but ISO)
* The symmetry types U1 (spin mixing: one block `ud` with both spins), SPSU2 and SPU1 (pairing: one block `nambu`,
  the spinor (d↑, d↓†)); `S.components()`, `S.degeneracy()` and `S.holes()` describe the blocks
* Δ and `h_loc` may mix the spins (U1) or carry pairing (SPSU2, SPU1); the particle-hole part of ∫Γ dω must vanish,
  as for a BCS bath. Hermiticity of `h_loc`, and spin symmetry in SPSU2, are checked to `symmetry_tolerance`; the
  result records `Gamma_symmetry_deviation`, `h_loc_symmetry_deviation` and, per twist, `anomalous_coupling`
* Γ that mixes bath-coupled orbitals in QS is solved on a chain with the same mixing
* In a block with off-diagonal elements a truncated solve breaks the Hermiticity of the spectral matrices of G and I
  at each frequency (an artifact of FDM's energy assignment): `spectral_hermiticity_deviation` in the result, a warning
  above `spectral_hermiticity_tolerance`, and the opt-in solve option `symmetrize_spectra` for the Hermitian part
* A warning when the smallest mesh frequency lies where the broadening overweights the points nearest to ω = 0
* The shipped `SIAM` with a field `B1` also in U1 and SPU1 (`B1` is required there, as in QSZ); `2orb-UJ` in U1 and
  SPSU2
* `density_interpolation` (`set_nrg_params`): the interpolation of Γ in the discretization, `steffen`, `linear` or by
  default `auto`, which is `linear` for SPSU2 (with `steffen` many solves with pairing were refused) and `steffen` otherwise
* `Solver(..., mpi=False)` makes no MPI calls, so that different ranks can solve different problems

### DMFT layer (`nrgljubljana_interface.dmft`)
* Causal projection of Δ and Σ, the self-energy from the auxiliary correlators (`Sigma_IFG`, `Sigma_FG`),
  `impurity_gf`, `occupancy`, `spectral_weight`, `spectral_distance`, `hilbert_transform`
* Lattices: `BetheLattice`, `TabulatedLattice`, `CallableLattice`
* `StrukturaLattice`: tight-binding, Wannier90 and DOS models with a matrix Σ from the optional package struktura; also
  for the `nambu` block of one orbital
* Mixing of Γ = −Im Δ: `LinearMixer`, `BroydenMixer`; chemical-potential control `MuControl`; `Convergence`
* `DMFTLoop`: the loop driver, with `stats.dat`, a checkpoint and history in HDF5, and `resume`; under MPI
* Blocks `ud` and `nambu` in the lattices, the occupancy and the loop: μ enters with τ₃ (−μ on a particle, +μ on a
  hole), and a hole counts 1 − N in the filling

### Fixes
* QSZ with a spin-dependent Δ: the templates coupled both spins through Γ of spin up, so every earlier QSZ result
  with Δ_up ≠ Δ_dn was wrong
* A short chain is no longer cut by the discretization (`xmax`), which changed the hoppings of very short runs
* A twist no longer inherits `xmax` and the other resolved parameters from an earlier twist or solve
* `hilbert_transform_elementwise` recursed infinitely

### Documentation
* New pages: the DMFT layer and the impurity level, solve options and results, defining a model, one page per
  shipped model; the guide scripts rewritten on the models and the DMFT layer
* The blocks of every symmetry type, spin mixing and pairing in `defining_models`; two guide examples, a transverse
  magnetic field (U1) and a magnetic impurity on a BCS superconductor (SPSU2, Yu-Shiba-Rusinov states)
* Two guide examples of DMFT for a tight-binding model, the Hubbard model on the square lattice: the lattice from
  struktura, and with t′ in closed form, with an explanation of struktura's settings
* `adding_models` and the template files of the guide removed


## Version 4.0.1

nrgljubljana_interface version 4.0.1 is a patch release that pins the c2py build
dependency to the 0.9.x release branch, keeping a fresh build compatible with
the released triqs 4.0.x, and adds README badges.

We thank all contributors: Thomas Hahn, Alexander Hampel, Nils Wentzell

Find below an itemized list of changes in this release.

### deps
* Pin c2py to the 0.9.x release branch for the 4.0.x release

### doc
* Add a build status badge and a Zenodo DOI badge to the README


## Version 4.0.0

nrgljubljana_interface version 4.0.0 is a compatibility release for TRIQS version 4.0.0.
It is based on the latest [app4triqs](https://github.com/TRIQS/app4triqs) skeleton and
ports the Python bindings to the new clair + c2py binding generator. The most notable
changes are:

* Run the `port_to_triqs4` script for the TRIQS 4.0 module renames (`triqs.gf` -> `triqs.gfs`, mesh modules moved to `triqs.mesh`)
* Use the latest app4triqs skeleton, including the new Kubernetes-based Jenkins setup
* Port the Python bindings from cpp2py to clair + c2py
* Replace the custom `point_mesh` with the TRIQS `refreq_log` mesh and align with the latest mesh conventions
* Add improved self-energy estimators and new problem template files

We thank all contributors: Jennifer Coulter, Thomas Hahn, Alexander Hampel, Henri Menke, Don Rolih, Dylan Simon, Nils Wentzell, Rok Zitko

Find below an itemized list of changes in this release.

### General
* Port to TRIQS 4.0 via the `port_to_triqs4` script
* Port the Python bindings to clair + c2py and regenerate the `solver_core` module
* Replace the custom `point_mesh` with the TRIQS `refreq_log` mesh and align with the latest mesh conventions
* Add improved self-energy estimators and the definitions they require
* Add new problem template files (SIAM/ISO particle-hole-symmetric case, updates to SIAM/QS, SIAM/QSZ, Holstein/Nph=10/QS, 2orb-UJ/QS)
* Add a note and instructions on implementing new models in nrgljubljana_interface
* Update the bundled NRG Ljubljana dependency to b2dc884
* Update the doxygen documentation in `container_set.hpp`, `params.hpp` and `solver_core.hpp`
* Clean up references to the old estimator
* Fix unrecognized Python tests

### cmake
* Fetch the NRG Ljubljana dependency through the CPM package manager, pinned to a fixed `rokzitko/nrgljubljana` commit
* Allow both static and dynamic builds of the nrgljubljana library
* Disable the Mathematica search on OSX
* Fix the test environments

### cpp
* Replace the deprecated OpenMP function `omp_get_nested`
* Fix the calls to NRG Ljubljana functions

### python
* Update test scripts and reference `.h5` files for the new self-energy estimator
* Replace deprecated `numpy.complex_` with `numpy.complex128`

### jenkins
* Migrate to the new Kubernetes-based Jenkins system
* Add the GSL and Boost dependencies to `jenkins/Dockerfile`, bump Boost to 1.88
* Disable IntelLLVM builds

### ghactions
* Modernize and simplify `build.yml`, building in parallel with Ninja
* Add the GSL, Boost-MPI and Boost-system dependencies
* Fix the macOS + clang build (libc++/libomp/unwind paths, OpenMP detection)

### doc
* Add a Flatiron Institute support notice to `README.md`


## Version 3.3.0

nrgljubljana_interface version 3.3.0 is a compatibility release for TRIQS version 3.3.0.

We thank all contributors: Thomas Hahn, Alexander Hampel, Henri Menke, Nils Wentzell

Find below an itemized list of changes in this release.

### General
* Add intel-linux toolset to boost build in the Dockerfile

### ghactions
* Remove clang build and add libboost-serialization-dev as a dependency


## Version 3.2.0

nrgljubljana_interface version 3.2.0 is a compatibility release for TRIQS version 3.2.0.

We thank all contributors: Thomas Hahn, Alexander Hampel, Dylan Simon, Nils Wentzell

Find below an itemized list of changes in this release.

### General
* Remove use of std::unary_function
* Use std::lower_bound over std::ranges::lower_bound
* Raise hilbert test tolerance
* Port to TRIQS 3.2


## Version 3.1.0

nrgljubljana_interface version 3.1.0 is a compatibility
release for TRIQS version 3.1.0.
* uses the latest [app4triqs/3.1.x](https://github.com/TRIQS/app4triqs) skeleton
* switches documentation to read-the-docs theme
* improves ghactions and jenkins configuration

We provide a more detailed description of the changes below.

### General
* C++20 fix: REQUIRES -> requires
* Disable osx gcc builds due to boost standard library incompatibility
* Fix get_interpolation_data in point_mesh.hpp for boundary points
* Porting to triqs 3.1 + nda + meshes
* Partial implementation of the template 2orb-UJt/QS
* Support from different structure of GF and Delta
* CLEAN problem : single-channel no-impurity problem
* read-in tdfdm (thermodynamics) results ; has_struct() function ; support for no-impurity problems ; keep_temp_dir variable

### jenkins
* Disable sanitization build due to compilation timeouts
* Fix link to boost tarball

We thank all contributors: Alexander Hampel, Dylan Simon, Nils Wentzell, Rok Zitko


## Version 3.0.0

nrgljubljana_interface version 3.0.0 is a compatibility
release for TRIQS version 3.0.0 that introduces compatibility
with Python 3 (Python 2 no longer supported)

We provide a more detailed description of the changes below.

General
-------
* Update nrgljubljana to release 2020.09
* Link cpp2py_module against triqs_py library
* Minor cleaning in doc/guide/hubbard.py
* Rename h5 output file for refreq_pts test
* Do not use TRIQS_MAKE_NVP macro in serialization function of point_mesh
* improved handling of chdir to temp dir (and return); libmkl_rt
* report OpenMP settings
* add blas/lapack dependency
* Note on temporary storage, NRG_WORKDIR and NRG_TEMPDIR environment variables
* temporary directory configurable via env variable NRG_TEMPDIR.. it's best to set it to a RAM disk, e.g. /dev/shm/ on Linux systems
* update DMFT code
* comment out unused section of code
* remove unused variables
* pass by ref arg to call()
* copy&move constructors & operator= for Interpolation and Integration classes
* project description added
* DMFT tutorial improvements
* DMFT tutorial cleanup + fixes
* object-oriented DMFT(NRG) implementation
* remove old files

doc
---
* Update version number in landing page
* Small simplification in A_to_nparrays function

jenkins
-------
* Be sure to add custom boost to LD_LIBRARY_PATH
* Install perl-Math-Complex for centos 8

cmake
-----
* Synchronize c++/nrgljubljana_interface/CMakeLists.txt with app4triqs skeleton

py3
---
* In point_mesh, use new signature of write/assert_hdf5_format_as_string
* Port all python files and notebooks to Python3
* Apply ports_to_triqs3 porting script

Contributors: Philipp Dumitrescu, Dylan Simon, Nils Wentzell, Rok Zitko


## Version 2.2.0

nrgljubljana_interface provides a C++ and Python
interfaces between "NRG Ljubljana" numerical
renormalization group code and TRIQS. It is
based on problem template files and does not
require Mathematica during computation.
Mathematica is only required for generating new
template files for custom Hamiltonians and 
symmetry types.

This is the initial release for this project.
