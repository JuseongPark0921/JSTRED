#!/bin/bash
# Generate muon pgun macros from io_group geometry (0°, 30°, 60°, 90° toward anode).
# Usage: ./prepare_macs_angled.sh [energy_GeV] [output_dir] [runs_per_config] [distance_from_anode_cm]
# Default: energy=3, output_dir=., runs_per_config=30
# Optional: distance_from_anode_cm=7 for tracks 7cm from anode (0° = parallel to anode)

ENERGY=${1:-3}
ODIR=${2:-.}
NRUNS=${3:-30}
DIST=${4:-}  # empty = use center; 7 = 7cm from anode

if [ -n "$DIST" ]; then
  python3 prepare_pgun_angled.py "$ENERGY" "$ODIR" "$NRUNS" "$DIST"
else
  python3 prepare_pgun_angled.py "$ENERGY" "$ODIR" "$NRUNS"
fi
