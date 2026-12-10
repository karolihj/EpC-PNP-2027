# Code for "Nanoscale numerical simulations explain apparently opposing experimental findings on ephaptic coupling"

by Karoline Horgmo Jæger and Aslak Tveito at Simula Research Laboratory.

## The two configurations

| Folder          | Arrangement   | Method | Language | Results in the paper |
|-----------------|---------------|--------|----------|----------------------|
| `end_to_end/`   | End to end, coupled through the cleft between the intercalated discs | 3D finite differences | MATLAB | Figures 3–12 |
| `side_by_side/` | Side by side, coupled through the cleft between the lateral membranes | 2D cross-section extruded to 3D, finite elements | C++ (MFEM) | Figure 13 |

Each folder has its own README, with instructions for running the simulations and plotting the results.

## Requirements

- `end_to_end/`: MATLAB, no need for any toolboxes.
- `side_by_side/`: MFEM 4.8 with SuiteSparse, and a C++11 compiler. MATLAB
  is only needed for plotting.

## AI Assistance Disclosure

Claude (Anthropic) was used to implement and test parts of this code and to clean up, document and structure it for sharing. The authors reviewed all code changes and results, and take full responsibility for the code.

