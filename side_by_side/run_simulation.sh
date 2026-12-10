#!/bin/bash
# Run one simulation: compute the resting state in 2D (if it has not been
# computed before), then run the 3D simulation.
#
# Usage: ./run_simulation.sh <geometry> <cleft width (nm)> <fNa (%)> <kappa>
#   geometry: round, short_planar or extended_planar
# Example: ./run_simulation.sh extended_planar 15 80 3
# Output: results/<geometry>_cleft_<width>nm_fNa_<fNa>_kappa_<kappa>.csv
set -e

geometry=$1
width=$2
fNa=$3
kappa=$4

case=${geometry}_cleft_${width}nm_fNa_${fNa}
mesh=meshes/${geometry}/cleft_${width}nm_fNa_${fNa}.msh
rest=rest_states/${case}
output=results/${case}_kappa_${kappa}.csv

if [ ! -f "$mesh" ]; then
    echo "The mesh $mesh does not exist"
    exit 1
fi
mkdir -p rest_states results

if [ ! -f "${rest}_phi.gf" ]; then
    echo "Computing the resting state: $rest"
    ./resting_state_2d -mesh "$mesh" -o "$rest"
fi

echo "Running the 3D simulation: $output"
./two_cells_3d -mesh "$mesh" -rest "$rest" -fNa "$fNa" -kappa "$kappa" -o "$output"
