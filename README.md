# 3D ice-shelf hydrofracture

This repository contains the code and input files to reproduce the simulations and figures of:

> Tim Hageman and G. Hilmar Gudmundsson, *Full-depth hydro-fracture is not a sufficient criterion for unbound lateral propagation in ice-shelves*, EGUsphere, 2026. [doi:10.5194/egusphere-2026-6175](https://doi.org/10.5194/egusphere-2026-6175)

The paper simulates a water-filled crevasse in a floating ice shelf, to find out when a fracture that reaches the ocean stays local and when it keeps growing sideways. It presents six simulations: ice-shelf thicknesses of 100 m and 200 m, each with far-field strain rates of 0, 1×10⁻¹⁰ and 1.5×10⁻¹⁰ s⁻¹, and a surface-water inflow of 0.1 m³/s. Each simulation first runs seven days of creep without fracture or inflow, then switches on the inflow and crack propagation for up to 7200 s.

The simulations use IceFEM, a parallel finite-element code written in C++ with PETSc. It solves simultaneously for the visco-elastic deformation of the ice, cohesive fracture on a prescribed vertical plane, and the water flow inside the fracture. The displacements use quadratic T-spline elements, refined towards the fracture plane, and the water pressure uses linear interface elements. Section 2 of the paper describes the model.

## Contents

| Folder | Contents |
| --- | --- |
| `IceFEM/` | C++ source of IceFEM, as used for the paper |
| `MeshGen/` | MATLAB mesh generator |
| `cases/` | Input files of the six simulations, as used for the paper |
| `scripts/` | Scripts to run one simulation, or all six as a Slurm job array |
| `PostProcessing/` | MATLAB scripts for Figs. 3 to 16 |
| `paper/` | Time series from the simulations in the paper, the list of plotted snapshots, and sources for Figs. 1 and 2 |
| `third_party/` | Notices for code by other authors |

## Overview

Reproducing the paper takes four steps:

1. Build IceFEM (C++, MPI, PETSc).
2. Generate the two meshes (MATLAB, about 20 minutes).
3. Run the six simulations (32 MPI processes each, 19 to 42 hours each).
4. Plot the figures (MATLAB).

Figs. 5 to 7 and 14 to 16 can also be plotted directly from the time series in `paper/reference/`, without steps 1 to 3 (see [section 4](#4-plot-the-figures)).

## Requirements

- **IceFEM:** CMake 3.18 or newer, a C++20 compiler, MPI, PETSc, parallel HDF5 including its high-level library, pkg-config, and the header-only libraries Eigen, RapidJSON and HighFive.
- **Mesh generator:** MATLAB with the Parallel Computing Toolbox and the Curve Fitting Toolbox, plus two external packages (see [section 2](#2-generate-the-meshes)).
- **Figures:** MATLAB, no toolboxes needed. Figs. 2b and 2c need Python 3 with NumPy and Matplotlib.
- **Run scripts:** Bash and Python 3; Slurm for the job array.

The simulations in the paper were run with the Intel oneAPI 2023a compilers and Intel MPI, on the University of Oxford Advanced Research Computing cluster. The code in this repository was also tested with GCC 11, Intel MPI 2021.10, PETSc 3.21.1, HDF5 1.14.3 and MATLAB R2025a.

## 1. Build IceFEM

Load the compiler and MPI environment, then from the repository root:

```sh
export PETSC_DIR=/path/to/petsc
export PETSC_ARCH=arch-name   # leave empty for a prefix installation of PETSc
cmake -S IceFEM -B build/icefem \
  -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
  -DICEFEM_LIBRARY_DIR=/path/to/libraries
cmake --build build/icefem --parallel
```

This builds the executable `build/icefem/IceCode`. Use the MPI compiler wrappers that PETSc was built with, and preferably the parallel HDF5 that PETSc uses.

Build options:

- `ICEFEM_LIBRARY_DIR` is a folder containing `eigen/`, `rapidjson/` and `HighFive/` source trees. Omit it if the headers are installed system-wide, or point to each one with `EIGEN_INCLUDE_DIR`, `RAPIDJSON_INCLUDE_DIR` and `HIGHFIVE_INCLUDE_DIR`.
- Set `HDF5_ROOT` if parallel HDF5 is installed separately from PETSc.
- PETSc can also be found through `PKG_CONFIG_PATH` instead of `PETSC_DIR`.
- `-DICEFEM_ENABLE_VTK=ON` adds an interactive visualization that needs VTK. It is not needed for the paper.

## 2. Generate the meshes

The mesh generator needs two external MATLAB packages. Download them and extract them so that the two check files exist:

| Package | Extract to | Check file |
| --- | --- | --- |
| [Meshpart v1.1, commit 22a5ca2](https://github.com/YingzhouLi/meshpart/archive/22a5ca28c83b22c98a01904527e8cd61786d7c70.zip) | `dependencies/meshpart/` | `dependencies/meshpart/src/geodice.m` |
| [IGA-FEM v2](https://sourceforge.net/projects/cmcodes/files/igafem-v2.zip/download) | `dependencies/igafem/` | `dependencies/igafem/nurbs-util/bezierExtraction.m` |

The archives extract into folders with other names, so rename them. IGA-FEM supplies the Bézier extraction routines and NURBS Toolbox 1.3.5. See [third_party/README.md](third_party/README.md) for their licences.

From the repository root:

```sh
matlab -batch "addpath('MeshGen'); generate_tmesh"
```

This writes the two meshes to `Meshes/`:

- `2.5k_100m_Mesh_dxMax25m_dxMin1.5625_c32.h5` (650 MB)
- `2.5k_200m_Mesh_dxMax25m_dxMin1.5625_c32.h5` (1.3 GB)

Both cover the 2500 m by 500 m quarter domain, with element sizes from 25 m down to 1.5625 m near the fracture plane, and are partitioned for 32 MPI processes. They take about 5 and 15 minutes to generate on 8 threads.

Other uses:

- One thickness only: `generate_tmesh(100)`.
- Packages in another location: `generate_tmesh([100 200], 'Meshes', false, '/path/to/meshpart', '/path/to/igafem')`. Setting the third argument to `true` plots the mesh.
- Check a mesh: `diagnose_mesh('Meshes/2.5k_100m_Mesh_dxMax25m_dxMin1.5625_c32.h5')`.

The generated meshes have the same nodes and elements as the meshes used for the paper, but a different partitioning, because the partitioner uses random trials. The partitioning slightly affects the iterative solution, so a rerun reproduces the paper closely but not exactly. In a test covering the creep stage and the first fracture steps, a rerun took the same time steps, its crack area agreed to within one element, and its displacements to within 0.1% (locally up to 1 mm).

## 3. Run the simulations

From the repository root, run one simulation, or submit all six as a Slurm job array:

```sh
./scripts/run_case.sh H_100_strainRate_0.0_Q_in0.1
sbatch scripts/run_all_cases.sbatch
```

Each simulation must run on exactly 32 MPI processes, because the meshes are partitioned for 32; IceFEM stops with an error otherwise. The case names are the folder names in `cases/`.

`run_case.sh` reads `cases/<case>/inputs.json`, writes the output to `Results_Sweep/<case>/Results/` and the log to `Logs/<case>.log`. It stops if the output folder already exists, so move old results away before rerunning a case. Set `ICECODE` to use an executable other than `build/icefem/IceCode`, and `MPI_LAUNCHER` to use a launcher other than `mpirun` (it must accept `-np 32`).

`run_all_cases.sbatch` requests one node with 32 cores, 200 GB of memory and 48 hours per simulation. Load your compiler and MPI environment before submitting, and add the account, partition or constraint options your cluster needs to the `sbatch` command.

For the paper, each simulation took 19 to 42 hours on 32 cores of an Intel Cascade Lake node and wrote 1 to 2.5 GB of output. Five simulations reached t = 7200 s. `H_100_strainRate_1e-10_Q_in0.1` reached the 48-hour limit at t ≈ 4944 s, after its crack had reached the far boundary at t ≈ 1369 s.

## 4. Plot the figures

Figs. 3 to 16 are plotted by `PostProcessing/AnimateData.m`, which writes one EPS file per figure panel to `Figures/`:

```sh
matlab -batch "addpath('PostProcessing'); AnimateData"
```

By default it reads the simulation output from `Results_Sweep/`. To use output stored elsewhere, pass the folder containing the six case folders: `AnimateData('/path/to/Results_Sweep')`. A second argument sets the output folder, and a third selects which figures to plot:

| Third argument | Plots | Data used |
| --- | --- | --- |
| `'all'` (default) | Figs. 3 to 16 | Simulation output |
| `'frames'` | Fracture-plane and displacement fields, Figs. 3, 4 and 8 to 13 | Simulation output |
| `'lines'` | Time series, Figs. 5 to 7 and 14 to 16 | Simulation output |
| `'reference'` | Time series, Figs. 5 to 7 and 14 to 16 | `paper/reference/` |

For example, `AnimateData([], [], 'reference')` plots the time series of the paper without running any simulation.

### Reference time series

`paper/reference/` holds the time series of the six simulations in the paper, one CSV file per case, taken from the IceFEM output file `Results/TimeData.hdf5`. The columns are simulation time (s), crack area in the quarter domain (m²), crack opening at the inlet (m), and effective inlet pressure (Pa), which is the water pressure times the saturation, S<sub>w</sub>p. Rows before t = 0 are the creep stage, during which the inlet opening holds the placeholder value −10⁹⁹. The figures show twice the quarter-domain crack area divided by the thickness, the opening in mm, and the effective pressure divided by ρ<sub>w</sub>g.

### Plotted snapshots

IceFEM writes the full fields every 10 time steps, to `Results/results_<step>.hdf5`. `paper/snapshot_panels.csv` lists, for each field panel, the case, the field, the time shown in the figure caption (`label_time_s`), the time step and time of the plotted output (`saved_step`, `saved_time_s`), the time step used as reference for the vertical displacement, and the trim used to crop the panel in LaTeX.

The caption times are those of the time step before the plotted output, so the plotted state is up to 10 s later than the caption states. For a new run, whose time steps may differ slightly, `AnimateData` selects the saved output closest to each caption time.

### Notes on the published figures

- In Figs. 3, 8, 10 and 11, the colourbar of the water saturation runs from 0 to 1000; divide by 1000 to obtain S<sub>w</sub>. The plotting code reproduces this.
- The panels in the paper were made with MATLAB R2024b on Windows. Other versions show the same data, but with lighter shading in the 3D panels and small differences in fonts and tick spacing.
- `PostProcessing/PlotFuncs/` also contains scripts for animations (`Make*Animations.m`). They are not needed for the figures.

### Figs. 1 and 2

`paper/figure_sources/` contains the EPS files of Figs. 1 and 2 as used in the paper, and their sources: `CaseOverview2.svg` (Fig. 1) and `FractureSketch.svg` (Fig. 2a) are Inkscape drawings, with equations set using the TexText extension, and `plot_fracture_relations.py` plots Figs. 2b and 2c:

```sh
python3 paper/figure_sources/plot_fracture_relations.py
```

which writes them to `paper/figure_sources/generated/`.

## Licence and citation

The code in this repository is available under the [MIT licence](LICENSE). Code by other authors keeps its own licence; see [third_party/README.md](third_party/README.md). If you use this code, please cite the paper above ([CITATION.cff](CITATION.cff)).

## Use of AI

An AI coding assistant was used to collect the research code and the pre- and post-processing scripts into this repository, and to check that they match the code used for the simulations in the paper. The author has checked the repository and is responsible for its accuracy.
