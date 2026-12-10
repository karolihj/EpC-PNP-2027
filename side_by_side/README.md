# Ephaptic coupling between two cells in the side-by-side configuration (3D PNP model)

This code simulates two cardiomyocytes lying side by side, coupled through
the extracellular cleft between them. The potential and the Na⁺, K⁺, Ca²⁺
and Cl⁻ concentrations are found by solving the Poisson–Nernst–Planck (PNP)
equations in the cells, the membrane and the extracellular space. The
prejunctional cell is driven by a prescribed holding potential near its far
end. 

For each simulation the code saves time traces of the potential and the
four concentrations at three points (the dots in Figure 2 of the paper):

| Point   | Location |
|---------|----------|
| `pre`   | In the prejunctional cell, 5 nm from the membrane at its far end (blue dot) |
| `cleft` | The centre of the cleft, opposite the centre of the Na⁺ channel cluster (red dot) |
| `post`  | In the postjunctional cell, 5 nm from the membrane at its far end (green dot) |

All three points lie in the plane through the centre of the Na⁺ channel
clusters.

## Contents

```
Makefile                 Builds the two programs
pnp_model.hpp/.cpp       Physical constants, ion and channel models, and the PNP solver
resting_state_2d.cpp     Computes the resting state in the 2D cross-section
two_cells_3d.cpp         The 3D simulation
run_simulation.sh        Runs one case: the resting state (if needed), then the 3D simulation
meshes/<geometry>/       The 2D meshes used in the paper
holding_potential/       The holding potential applied to the prejunctional cell
plot_trace.m             Plots a time trace from a simulation
```

The output is written to `rest_states/` and `results/`. `run_simulation.sh`
creates these folders when they do not exist.

## Dependencies

- **MFEM 4.8**, a serial build with SuiteSparse (UMFPACK).
  - The code was developed with MFEM 4.8 built with Apple clang and Homebrew's
    `suite-sparse`.
  - The LU factorisation uses METIS ordering, so SuiteSparse must be built
    with METIS. 
  - An example build on macOS:
    ```bash
    git clone --branch v4.8 https://github.com/mfem/mfem.git ~/mfem-4.8
    cd ~/mfem-4.8
    make serial -j 8 MFEM_USE_SUITESPARSE=YES \
        SUITESPARSE_OPT="-I$(brew --prefix suite-sparse)/include/suitesparse" \
        SUITESPARSE_LIB="-L$(brew --prefix suite-sparse)/lib -lklu -lumfpack -lcholmod -lcolamd -lamd -lsuitesparseconfig"
    ```
- **A C++11 compiler.** The Makefile uses the compiler and flags from MFEM's
  `config/config.mk`.
- **MATLAB**, for plotting with `plot_trace.m`. R2026b was used in the paper.

## Building

```bash
make MFEM_DIR=/path/to/mfem-4.8
```

`MFEM_DIR` is the folder where MFEM was built. The default is
`~/mfem-4.8`. The build makes the executables `resting_state_2d` and
`two_cells_3d`.

## Running a simulation

```bash
./run_simulation.sh <geometry> <cleft width (nm)> <fNa (%)> <kappa>
```

For example:

```bash
./run_simulation.sh extended_planar 15 80 3
```

- `geometry` is the shape of the facing sides of the cells:
  - `round`: circular cells;
  - `short_planar`: a 2 µm flat contact region;
  - `extended_planar`: a 10 µm flat contact region.
- `cleft width` is the distance between the two cell membranes.
- `fNa` is the percentage of a cell's Na⁺ channels that lie in the cluster
  facing the cleft.
- `kappa` is the factor by which diffusion is reduced in the cleft.

The script uses the mesh `meshes/<geometry>/cleft_<width>nm_fNa_<fNa>.msh`.
If no resting state exists yet for that mesh, it first computes one with
`resting_state_2d` (about 30 s). It then runs `two_cells_3d`, which writes:

```
results/<geometry>_cleft_<width>nm_fNa_<fNa>_kappa_<kappa>.csv
```

**Meshes included.** All combinations used in the paper are in `meshes/`:
- the three geometries;
- the cleft widths 5, 10, 15, 20, 30, 40, 60 and 80 nm;
- fNa = 1, 2, 5, 10, 20, 50 and 80 %.

## Plotting

From this folder:

```matlab
file = 'results/extended_planar_cleft_15nm_fNa_80_kappa_3.csv';
figure
plot_trace('phi', 'pre', file)
plot_trace('phi', 'post', file)
```

`plot_trace(variable, point, filename)` takes:
- `variable`: `'phi'`, `'Na'`, `'K'`, `'Ca'` or `'Cl'`;
- `point`: `'pre'`, `'cleft'` or `'post'`.

Each call adds a trace to the current axes, so you can compare points,
variables or simulations in one plot. By default the legend shows the
variable and the point. To compare simulations, give each trace a legend
label as a fourth argument:

```matlab
figure
plot_trace('phi', 'cleft', 'results/extended_planar_cleft_15nm_fNa_80_kappa_3.csv', '15 nm')
plot_trace('phi', 'cleft', 'results/extended_planar_cleft_20nm_fNa_80_kappa_3.csv', '20 nm')
```

### Output format

The output is a CSV file with one row per time step, starting at t = 0.
The columns are:

```
t, phi_pre, Na_pre, K_pre, Ca_pre, Cl_pre, phi_cleft, ..., Cl_post
```

Units: t is in ms, the potential phi in mV, and the concentrations in mM.

## The model

### Geometry

The meshes in `meshes/` describe the 2D cross-section:
- two circular cells, each with radius 10 µm and a 5 nm thick membrane;
- a 50 µm × 30 µm box of extracellular space around them;
- the facing sides of the cells flattened over 0, 2 or 10 µm (`round`,
  `short_planar`, `extended_planar`), with the cleft between them.

The membrane of each cell is divided into four patches. From the cleft to the
far end of the cell, they are:
- centre: the width of the Na⁺ channel cluster;
- para: out to 1 µm from the middle;
- mid: out to 5 µm from the middle;
- bulk: the rest.

The holding electrode is a small circular hole in the prejunctional cell, near
its far end.

### Holding potential

`holding_potential/grandi_ap.txt` has two columns: t (ms)
and the potential (mV). It is a Grandi et al. action potential stimulated by 
an exponential foot:

V = V_rest + δ (exp(t/τ) − 1), with τ = 0.25 ms and δ = 5 mV.
