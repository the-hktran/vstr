# ***V***ibrational ***STR***ucture

`vstr` is a Python-based package of vibrational structure methods based on advances in electronic structure theory.

## Dependencies

### Python Dependencies
- NumPy (`<2.0`)
- SciPy
- Cython
- Pybind11
- Matplotlib
- Numdifftools
- PySCF and its dependencies
- h5py
- Numba
- xfacpy (Tensor Cross Interpolation)
<!--* maxvolpy
- TnTorch-->

### C++ and Fortran Dependencies
- C++20-capable compiler (e.g., GCC 12+) and GNU Fortran (`gfortran` 12+)
- CMake (`>=3.20`), Meson, and Ninja
- Armadillo and OpenBLAS (required by `xfacpy`)
- Eigen
- Boost
- Spectra

## Installation

`vstr` includes an `environment.yml` file and a top-level `Makefile` that automate Conda environment creation, building `xfacpy` (with Conda's Armadillo), compiling the Fortran potential/dipole extensions (`h2o_n_pot` and `h2o_n_dip`), and installing `vstr` in editable mode.

### 1. Clone the Repository

```bash
git clone https://github.com/the-hktran/VibrationalStructure.git vstr
cd vstr
```

### 2. Create the Conda Environment

Create and activate the `vstr` environment from `environment.yml`:

```bash
make env
conda activate vstr
```

*(Alternatively, run `conda env create -f environment.yml && conda activate vstr` directly.)*

### 3. Build Dependencies, Extensions, and `vstr`

With the `vstr` Conda environment active, run:

```bash
make all
```

This executes the full build pipeline:
1. **`make xfac`**: Clones `tensor4all/xfac` (to `../xfac` by default), initializes its submodules (`Catch2`, `carma`, `pybind11`), links against Conda's Armadillo, compiles `xfacpy` with C++20, and installs `xfacpy*.so` into `site-packages`.
2. **`make potentials`**: Compiles the Fortran potential energy surface extension (`h2o_n_pot`).
3. **`make dms`**: Compiles the Fortran dipole moment surface extension (`h2o_n_dip`).
4. **`make vstr`**: Installs `vstr` in editable mode (`pip install --no-build-isolation --no-deps -e .`) and compiles its C++ extensions.
5. **`make verify`**: Runs an import and runtime path check (`VSTR_EXAMPLES_DIR`, `xfacpy`, `h2o_n_pot`, `h2o_n_dip`).

### Optional Build Flags & Partial Rebuilds

- **Custom paths or parallel jobs:**
  ```bash
  make all CONDA_ENV=vstr XFAC_DIR=/path/to/xfac NPROC=8
  ```
- **Rebuild only `vstr` and Fortran extensions after local code edits:**
  ```bash
  make potentials dms vstr verify
  ```
- **Clean build artifacts:**
  ```bash
  make clean
  ```

### Running an Example

```bash
cd vstr/examples
python run_nmode_vhci.py h2o.xyz
```

*(Note: Importing `vstr` automatically sets `VSTR_EXAMPLES_DIR` to the installed `vstr/examples` directory so the Fortran PES and DMS modules locate their coefficient files without manual environment configuration.)*

## Features

- Vibrational Self-Consistent Field (**VSCF**)
- Vibrational Heat-Bath Configuration Interaction (**VHCI**) in harmonic oscillator product bases and VSCF modal bases using the following potentials:
  - Taylor Series PES
  - n-Mode Potential (up to 3-Mode)
  - Approximate Tensor Train Potential using Cross Approximation
- Epstein-Nesbet Perturbation Theory of Second Order on top of VHCI solutions done deterministically, stochastically, and semi-stochastically (**VHCI+PT2**)
- Optimized Coordinates for VSCF (**OC-VSCF**)
- Numerical PES derivatives computed at various levels of theory up to sextic through the use of PySCF
- IR spectral intensities and frequencies determined from VHCI using a dipole surface expansion or an n-Mode dipole surface

## Author

Written by Henry K. Tran (hkt2112@columbia.edu) based on code written by Jonathan H. Fetherolf at https://github.com/berkelbach-group/VHCI. 

## Publications

- Semistochastic VHCI+PT2 and VSCF references: H. K. Tran and T. C. Berkelbach, "Vibrational heat-bath configuration interaction with semistochastic perturbation theory using harmonic oscillator or VSCF modals", J. Chem. Phys. 159, 194101 (2023) https://doi.org/10.1063/5.0172702
- VHCI and VHCI+PT2: J. H. Fetherolf and T. C. Berkelbach, "Vibrational heat-bath configuration interaction", J. Chem. Phys. 154, 074104 (2021) https://doi.org/10.1063/5.0035454
