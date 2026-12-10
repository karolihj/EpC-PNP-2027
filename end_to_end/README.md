# Ephaptic coupling between two cells in the end-to-end configuration (3D PNP model)

This code simulates two cardiomyocytes placed end to end, coupled through
the cleft between their intercalated discs (IDs). The potential and the Na⁺,
K⁺, Ca²⁺ and Cl⁻ concentrations are found by solving the
Poisson–Nernst–Planck (PNP) equations in the cells, the membrane and the
extracellular space. The prejunctional cell is driven by a prescribed holding
potential at its far end. The model is symmetric about the middle of the
cells in y and z, so only a quarter of the domain is simulated.

Each simulation saves the solution at all mesh nodes. `plot_trace.m` plots
the potential or a concentration as a function of time at these points and
sheets (see Figure 1 of the paper):

| Location      | Where |
|---------------|-------|
| `pre`         | In the prejunctional cell, at its far end (blue dot) |
| `pre_ID`      | In the cleft, next to the prejunctional ID membrane, averaged over the Na⁺ channel cluster nearest the middle of the ID (red dot) |
| `post_ID`     | The same, next to the postjunctional ID membrane (black dot) |
| `post`        | In the postjunctional cell, at its far end (green dot) |
| `pre_ID_avg`  | Average over the layer of mesh nodes in the cleft next to the prejunctional ID membrane |
| `cleft_avg`   | Average over the layer of mesh nodes closest to the middle of the cleft |
| `post_ID_avg` | Average over the layer of mesh nodes in the cleft next to the postjunctional ID membrane (the purple sheet in the paper's figures) |

The points `pre` and `post` lie in the middle of the cells in the y and z directions.

## Contents

```
run_simulation.m          Runs one case: the resting state (if needed), then the simulation
resting_state.m           Computes the resting state
set_up_model.m            Geometry, channels, parameters and mesh
model_parameters.m        Physical constants, time steps and mesh
set_up_dx.m, set_up_dy.m, set_up_dz.m
                          The mesh in each direction
set_up_mesh.m             Indices of the boundary, holding patch and channel nodes,
                          and of the ghost nodes of the quarter domain
set_up_lateral_channels.m Channels on the lateral membranes
set_up_ICD_channels.m     Channel clusters in the ID membranes
set_up_gap_junctions.m    Gap junctions between the ID membranes
solve_system.m            The PNP solver
set_up_matrix.m           Matrix of the coupled system in one time step
set_up_phi_matrix.m       Matrix of the Poisson equation (initial potential)
apply_symmetry.m          Mirror conditions at the ghost nodes of the quarter domain
ion_channel_flux.m        Channel fluxes
gap_junction_flux.m       Gap junction fluxes
*Ch_kinetics.m            Gating equations (Na, CaL, to)
*Ch_open_probability.m    Open probabilities (Na, CaL, to, K1)
start_at_rest.m           Steady-state gates and the shift of the holding potential
steady_state_gates.m      Steady-state gating variables
diffusion_coefficient.m, permittivity.m, initial_conditions.m,
in_cell.m, in_cleft.m, in_membrane.m, x_y_z_from_idx.m
                          Material parameters and geometry helpers
holding_potential/        The holding potential applied to the prejunctional cell
measurement_nodes.m       Mesh nodes of the points and sheets above
activation_delay.m        Activation delay of a simulation
plot_trace.m              Plots a time trace from a simulation
```

The code writes its output to `rest_states/` and `results/`, and it creates these folders when it needs them.

## Dependencies

- **MATLAB**, with no toolboxes. R2026b was used in the paper.

## Running a simulation

From this folder, in MATLAB:

```matlab
run_simulation(num_clusters, cleft_width, fNa, kappa)
```

For example:

```matlab
run_simulation(16, 15, 80, 3)
```

- `num_clusters` is the number of Na⁺ channel clusters in each ID, 16 or 100.
- `cleft_width` is the distance between the two ID membranes (nm).
- `fNa` is the percentage of a cell's Na⁺ channels that lie in the ID.
- `kappa` is the factor by which diffusion is reduced in the cleft.

Options, given as name–value pairs:

- `'N_gj'`: the number of 100 pS gap junction channels, spread evenly over
  the ID (default 0, no gap junctions). The gap junction conductance is
  G_gap = N_gj × 100 pS.
- `'fK1'`: the percentage of a cell's K1 channels that lie in the ID, at the
  same places as the Na⁺ clusters (default 0).
- `'Tstop'`: the simulated time in ms. The default is 1.75 ms. With gap
  junctions the default is 2.5·√(100/N_gj) ms, since the activation is
  slower with fewer gap junctions. With `N_gj` below 20 and a cleft of 30 nm
  or more, the activation can come much later, so the default is 25 ms.

If no resting state exists yet for the case, `run_simulation` first computes
one with `resting_state` and saves it in `rest_states/`. It then runs the
simulation, prints the activation delay and writes:

```
results/<num_clusters>clusters_cleft_<width>nm_fNa_<fNa>_kappa_<kappa>.mat
```

With the options, `_fK1_<fK1>` and `_Ngj_<N_gj>` are added to the file name.

## Plotting

From this folder:

```matlab
file = 'results/16clusters_cleft_15nm_fNa_80_kappa_3.mat';
figure
plot_trace('phi', 'pre', file)
plot_trace('phi', 'post', file)
```

`plot_trace(variable, location, filename)` takes:
- `variable`: `'phi'`, `'Na'`, `'K'`, `'Ca'` or `'Cl'`;
- `location`: one of the points `'pre'`, `'pre_ID'`, `'post_ID'` and
  `'post'`, or one of the sheet averages `'pre_ID_avg'`, `'cleft_avg'` and
  `'post_ID_avg'` (see the table above).

Each call adds a trace to the current axes, so you can compare locations,
variables or simulations in one plot. By default the legend shows the
variable and the location. To compare simulations, give each trace a legend
label as a fourth argument:

```matlab
figure
plot_trace('phi', 'post_ID_avg', 'results/16clusters_cleft_15nm_fNa_80_kappa_3.mat', '15 nm')
plot_trace('phi', 'post_ID_avg', 'results/16clusters_cleft_20nm_fNa_80_kappa_3.mat', '20 nm')
```

The activation delay of a simulation is found with:

```matlab
load(file, 'phi', 'G')
activation_delay(phi, G)
```

### Output format

Each result file holds:

| Variable   | Contents |
|------------|----------|
| `phi`      | The potential (mV), N × (number of time points) |
| `C`        | The concentrations (mM) of Na⁺, K⁺, Ca²⁺ and Cl⁻, N × 4 × (number of time points) |
| `G`        | The parameters, the mesh, and `G.nodes`, the nodes of the points and sheets above |
| `channels` | The channels, with their mesh nodes and the gating variables in `states_t` |
| `cpu_time` | The run time (s) |

The solution is saved every 0.01 ms, starting at t = 0. Mesh node number n
has the indices (i, j, k) in the x, y and z directions, with
n = i + (j−1)·Nx + (k−1)·Nx·Ny. `x_y_z_from_idx(n, G)` gives its
coordinates (nm).

The solution covers a quarter of the domain: y and z from 0 to the middle
of the cells. With `Ny = G.Ny` and `Nz = G.Nz`, the nodes with j = Ny − 1
or k = Nz − 1 lie on the middle of the cells, and the nodes with j = Ny or
k = Nz are ghost nodes, mirror images of the nodes with j = Ny − 2 or
k = Nz − 2. The solution on the rest of the domain follows from the symmetry.

## The model

### Geometry

All lengths are in nm. The coordinates are the same as in the paper: the
cells lie along x, and the cross-section is the y–z plane.

- Two cells of length 50 µm, end to end along x, each with an 18 µm × 18 µm
  cross-section. They represent the halves of two cells next to the ID, so
  the cell centres are 100 µm apart.
- A 5 nm thick membrane around each cell.
- Extracellular space of 1 µm on each side in y and z, and the cleft of
  width `cleft_width` between the two ID membranes.

The Na⁺ channel clusters in each ID membrane sit on a square grid, 4 × 4
for 16 clusters and 10 × 10 for 100 clusters, with the same gap between the
clusters and to the edge of the ID. Each cluster is a square that holds
1/`num_clusters` of the ID Na⁺ channels, so its size depends on `fNa`
(600 nm for 16 clusters and 240 nm for 100 clusters at fNa = 80 %).

The holding potential is applied over the central part of the left
boundary (x = 0), about 10 µm × 10 µm: the mesh nodes within 5 µm of the
middle in y and z with 100 clusters, and a patch with edges at mesh cell
edges, about 9 µm wide, with 16 clusters. The boundary conditions are:
- on the y and z sides of the box: φ = 0, and the bulk extracellular
  concentrations;
- on the two ends of the box (x = 0 and x = L_x): no flux, except in the
  holding patch, where φ is the holding potential and the concentrations are
  kept constant.

The geometry, the channels and the holding patch are symmetric about the
planes through the middle of the cells, y = L_y/2 and z = L_z/2. The
solution is then symmetric too, so only the quarter with y ≤ L_y/2 and
z ≤ L_z/2 is simulated. The mesh has a cell centred on each of the two
planes, and one layer of ghost cells beyond them, with the values of their
mirror images (`apply_symmetry.m`).

### Holding potential

`holding_potential/grandi_ap.mat` holds the struct `V_hold_data`, with the
time `t` (ms) and the potential `ui` (mV). It is a Grandi et al. action
potential stimulated by an exponential foot:

V = V_rest + δ (exp(t/τ) − 1), with τ = 0.25 ms and δ = 5 mV.

### Numerical method

The PNP equations are discretised with finite differences on a mesh of
box-shaped cells, one node in the middle of each cell.

- Mesh: the cells next to the membranes are 0.5 nm wide. In x, they double
  towards the middle of the cleft. From the ID into the cells, they double
  up to 4 nm and then grow by a factor 4 up to about 4 µm, and the rest of
  each cell is split into four equal parts. In y and z, there is one mesh
  cell for each cluster and each gap between clusters with 100 clusters.
  With 16 clusters, each cluster is split into two mesh cells, and each gap
  into cells no wider than half the gap of a 10 × 10 grid of clusters of
  the same size.
- Time stepping: the concentrations and the potential are found together
  in each time step of 0.01 ms, from a linear system (`set_up_matrix.m`).
  The gating variables are updated before that with forward Euler steps of
  0.0001 ms. For these, the potential is extrapolated to the middle of the
  time step from the two previous steps, 1.5 φⁿ − 0.5 φⁿ⁻¹, which avoids
  a first-order lag between the gates and the potential.
