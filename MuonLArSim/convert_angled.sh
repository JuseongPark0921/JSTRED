#!/bin/bash
# Convert angled muon pgun CSVs to HDF5. Run after Geant4 simulation.
# Usage: ./convert_angled.sh [indir] [pattern] [h5out]
# Default: indir=angled_output, pattern=60deg, h5out=muon_60deg_center.hdf5

INDIR=${1:-angled_output}
PATTERN=${2:-60deg}
H5OUT=${3:-muon_60deg_center.hdf5}

python3 convert_angled.py "$INDIR" "$PATTERN" "$H5OUT"
