# rhoRelativityFoam

An OpenFOAM solver for **inviscid special relativistic hydrodynamics (SRHD)**, built on `rhoCentralFoam`.

The solver integrates the special relativistic Euler equations in conservative form (c = 1 units) with a central-upwind finite-volume scheme. It runs on arbitrary unstructured meshes.

> **Status: tested, under active development.**
> The solver has been validated on the relativistic Sod shock tube and a cylindrical (Sedov-type) blast wave. More examples, including a **relativistic jet** and a **2D Riemann problem**, will be added. See the [Roadmap](#roadmap).

## Features

- Relativistic conserved variables `D`, `S`, `tau` and the SRHD flux functions
- Kurganov-Tadmor and Kurganov-Noelle-Petrova central-upwind fluxes, selectable at run time
- Relativistic characteristic wave speeds
- MUSCL reconstruction of primitive variables with the van Leer limiter (OpenFOAM `vanLeer` scheme)
- Iterative (Newton-Raphson) recovery of primitive variables from conserved variables, with floors to keep the state physical
- Ideal-gas equation of state, `p = (gamma - 1) rho epsilon`
- Explicit Euler time integration with an adaptive, Courant-limited time step
- Second-order accurate in space, first-order in time
- Inviscid only: no viscosity, heat conduction or magnetic field

## Requirements

- OpenFOAM [version and fork, e.g. OpenFOAM.com v2606], sourced in your shell
- A C++ compiler supported by your OpenFOAM installation
- Optional, for post-processing: ParaView, Python 3 with NumPy, SciPy and Matplotlib

## Build

```bash
git clone [repository URL]
cd rhoRelativityFoam
wmake
```

This builds the `rhoRelativityFoam` executable into `$FOAM_USER_APPBIN`.

## Run

Run any case from the `examples` directory as a normal OpenFOAM case:

```bash
cd examples/sodShockTube
blockMesh
setFields
rhoRelativityFoam
```

Open the results in ParaView (`paraFoam` or `touch case.foam`).

### Setup notes

- Velocities in the input files are fractions of c, so `|U| < 1`.
- `rho`, `p` and `T` are read through `psiThermo`; the specific internal energy follows from the thermophysical model.
- Use `Comax` of about 0.2 or lower; the test cases use 0.2.
- Fluxes and reconstruction are selected in `system/fvSchemes` and `system/fvSolution`, as in `rhoCentralFoam`.

## Test cases

| Case | Dimensions | Purpose | Status |
|------|------------|---------|--------|
| Relativistic Sod shock tube | quasi-1D | Rarefaction, contact and shock capturing; L1 error and convergence against the exact solution; comparison with PLUTO (HLL, HLLC) | Done |
| Cylindrical blast wave (Sedov-type) | 2D | Multidimensional behaviour, symmetry preservation, strong shock, pressure jump of 1e4 | Done |
| Relativistic jet | 2D | Shear layers, beam and cocoon structure | Planned |
| 2D Riemann problem | 2D | Interacting shocks and contacts, multidimensional robustness | Planned |

### Validation summary

Relativistic Sod problem (rho = 10, p = 13.33 on the left; rho = 1, p = 1e-6 on the right; gamma = 5/3; t = 0.5), relative L1 error against the exact solution on the finest mesh (800 cells):

| Scheme | p | rho | T |
|--------|------|------|------|
| Kurganov (rhoRelativityFoam) | 0.15% | 0.32% | 0.25% |
| Tadmor (rhoRelativityFoam) | 0.15% | 0.32% | 0.25% |
| HLL (PLUTO) | 0.16% | 0.38% | 0.28% |
| HLLC (PLUTO) | 0.16% | 0.38% | 0.28% |

Observed convergence order is about 1, as expected for a solution containing discontinuities. See the paper for the full details.

## Repository layout

[Adjust to match your repository.]

```
rhoRelativityFoam/
├── rhoRelativityFoam.C
├── createFields.H
├── Make/
├── examples/
│   ├── sodShockTube/
│   └── blastWave/
├── pluto/              PLUTO input files for the Sod comparison
├── scripts/            exact solution, L1 error and plotting scripts
└── README.md
```

## Limitations

- Inviscid, ideal-gas equation of state only
- First-order explicit time integration
- Validated so far on Cartesian meshes only
- The blast wave has not yet been compared against an exact Sedov-Taylor profile

## Roadmap

**More examples in this repository**

- [ ] 2D relativistic Riemann problem
- [ ] Relativistic jet
- [ ] Comparison of the blast wave with an exact Sedov-Taylor solution

**Planned extensions of this solver (each with its own paper)**

- [ ] Viscous relativistic hydrodynamics with a causal formulation
- [ ] Relativistic MHD
- [ ] Higher-order time integration (for example SSP Runge-Kutta)
- [ ] General relativistic metrics (for example relativistic Bondi accretion)

**Related solvers (separate publications and repositories)**

- [ ] Further hydrodynamics (HD) and MHD solvers for astrophysical flows
- [ ] Solvers with radiation
- [ ] Solvers with particles

The aim is a family of OpenFOAM-based solvers for astrophysical fluid dynamics, with `rhoRelativityFoam` as the base. New papers will accompany each major extension, and this README will link to them as they appear.

## Citation

If you use this solver, please cite:

```bibtex
@article{Bandi2026rhoRelativityFoam,
  author  = {Bandi, Sai Veeresh},
  title   = {rhoRelativityFoam: Development and validation of an OpenFOAM solver for inviscid special relativistic hydrodynamics},
  journal = {[journal / arXiv identifier]},
  year    = {2026}
}
```

A Zenodo DOI for tagged releases: [DOI].

## License

This solver is derived from OpenFOAM's `rhoCentralFoam` and is distributed under the **GNU General Public License v3.0**. See `LICENSE`.

OpenFOAM is a registered trademark of OpenCFD Ltd (ESI Group) and of the OpenFOAM Foundation. This project is not approved or endorsed by either.

## Contact

Sai Veeresh Bandi, veeresh71298rs@gmail.com
Issues and pull requests are welcome.
