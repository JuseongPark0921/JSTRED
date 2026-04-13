#!/usr/bin/env bash
# Geant4 only: 5 keV e- on an 8 cm y–z grid, 20 cm from anode (defaults).
# Produces CSVs under OUTDIR/, then convert with convert_angled.py (see script footer).
#
# Usage (from MuonLArSim/):
#   ./run_pointgrid_5keV_geant4.sh
#   OUTDIR=my_grid ./run_pointgrid_5keV_geant4.sh --pitch-cm 8 --ny 7 --nz 7
#
set -euo pipefail
MUON_DIR="$(cd "$(dirname "$0")" && pwd)"
OUTDIR="${OUTDIR:-pointgrid_5keV}"

cd "$MUON_DIR"
mkdir -p "$OUTDIR"
python3 prepare_pgun_pointgrid_5keV.py "$OUTDIR" "$@"
echo "=== Running MuonLArSim ==="
./MuonLArSim "$OUTDIR/pgun_e_pointgrid_5keV.mac"
echo "=== Merging per-shot CSVs (Geant4 closes file after each beamOn 1) ==="
python3 merge_pointgrid_csv.py "$OUTDIR"
echo "=== Done. Next: ==="
echo "  python3 convert_angled.py \"$OUTDIR\" pointgrid5keV muon_pointgrid5keV.hdf5"
