#!/usr/bin/env bash
# =============================================================================
# Re-run from TRED onward using the zdeg segment HDF5 that matches the
# AngledMuonGen Geant4 macro:
#   MuonLArSim/AngledMuonGen/pgun_mu_zdeg_3p00GeV.mac
#
# Does NOT run Geant4 or convert_angled — expects:
#   MuonLArSim/<RUN_TAG>/muon_<RUN_TAG>.hdf5
# Default RUN_TAG is AngledMuonGen (i.e. .../AngledMuonGen/muon_AngledMuonGen.hdf5).
#
# Geant4 + HDF5 prep (run once), from MuonLArSim/ so CSVs land under AngledMuonGen/:
#   cd AngledMuonGen && ../MuonLArSim pgun_mu_zdeg_3p00GeV.mac
#   cd .. && python3 convert_angled.py AngledMuonGen "zdeg" AngledMuonGen/muon_AngledMuonGen.hdf5
#
# Steps: tred fullsim → many_muons → tredsim_to_root → analyze_events
#
# Usage (from MuonLArSim/):
#   ./run_zdeg_from_tred.sh
#   RUN_TAG=other_dir ./run_zdeg_from_tred.sh   # if you use another output folder
#
# Env:
#   RUN_TAG     Subdir under MuonLArSim + HDF5 basename (default: AngledMuonGen). Alias: OUT_Z.
#   MUON_DIR    (default: .../MuonLArSim)
#   TRED_DIR    (default: .../tred)
#   DATAS_DIR   npz / hdf5 / root output (default: tred/JS/datas/angled_tests)
#   TRED_CONFIG (default: tests/playground/angled_config.yaml)
#   PLOT_OUT    analyze_events --output (default: tred/JS/analysis/output/hitQ_<RUN_TAG>)
#   SKIP_ANALYSIS  if 1, stop after ROOT (no PNGs)
#
# Requires: CUDA for tred fullsim; uv; python3
# =============================================================================
set -euo pipefail

LAB_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
MUON_DIR="${MUON_DIR:-$LAB_ROOT/MuonLArSim}"
TRED_DIR="${TRED_DIR:-$LAB_ROOT/tred}"
DATAS_DIR="${DATAS_DIR:-$TRED_DIR/JS/datas/angled_tests}"
TRED_CONFIG="${TRED_CONFIG:-tests/playground/angled_config.yaml}"
SKIP_ANALYSIS="${SKIP_ANALYSIS:-0}"

TAG="${RUN_TAG:-${OUT_Z:-AngledMuonGen}}"

_SAFE_TAG="${TAG//[^A-Za-z0-9._-]/_}"
SEGMENT_HDF5="$MUON_DIR/$TAG/muon_${TAG}.hdf5"
NPZ_PATH="$DATAS_DIR/${TAG}_muon_TREDsim.npz"
HITS_H5="$DATAS_DIR/${TAG}_muon_TREDsim_hits.hdf5"
EFFQ_H5="$DATAS_DIR/${TAG}_muon_TREDsim_effq.hdf5"
HITS_ROOT="$DATAS_DIR/${TAG}_muon_TREDsim_hits.root"
EFFQ_ROOT="$DATAS_DIR/${TAG}_muon_TREDsim_effq.root"
PLOT_OUT="${PLOT_OUT:-$TRED_DIR/JS/analysis/output/hitQ_${_SAFE_TAG}}"

if [[ ! -f "$SEGMENT_HDF5" ]]; then
  echo "ERROR: segment HDF5 not found:"
  echo "  $SEGMENT_HDF5"
  echo "Build zdeg segments from AngledMuonGen/pgun_mu_zdeg_3p00GeV.mac, e.g. from MuonLArSim/:"
  echo "  cd AngledMuonGen && ../MuonLArSim pgun_mu_zdeg_3p00GeV.mac"
  echo "  cd .. && python3 convert_angled.py AngledMuonGen \"zdeg\" AngledMuonGen/muon_AngledMuonGen.hdf5"
  exit 1
fi

echo "=== zdeg (AngledMuonGen): TRED → analysis (reuse segment) ==="
echo "    RUN_TAG=$TAG"
echo "    SEGMENT_HDF5=$SEGMENT_HDF5"
echo "    DATAS_DIR=$DATAS_DIR"
echo "    PLOT_OUT=$PLOT_OUT"
echo ""

mkdir -p "$DATAS_DIR" "$PLOT_OUT"

echo "=== 1. tred fullsim (CUDA) ==="
cd "$TRED_DIR"
uv run tred -c "$TRED_CONFIG" fullsim \
  -i "$SEGMENT_HDF5" \
  -o "$NPZ_PATH"

echo "=== 2. many_muons: npz → hits / effq HDF5 ==="
cd "$TRED_DIR/2x2_ql"
uv run python filter_mc_events/many_muons.py "$NPZ_PATH" "$DATAS_DIR" hits
uv run python filter_mc_events/many_muons.py "$NPZ_PATH" "$DATAS_DIR" effq

echo "=== 3. HDF5 → ROOT ==="
python3 filter_mc_events/tredsim_to_root.py "$HITS_H5" "$HITS_ROOT"
python3 filter_mc_events/tredsim_to_root.py "$EFFQ_H5" "$EFFQ_ROOT"

if [[ "$SKIP_ANALYSIS" != "1" ]]; then
  echo "=== 4. analyze_events ==="
  uv run python ../JS/analysis/analyze_events.py \
    "$HITS_ROOT" \
    "$EFFQ_ROOT" \
    --output "$PLOT_OUT"
  echo ""
  echo "Done. Plots: $PLOT_OUT"
else
  echo "SKIP_ANALYSIS=1 — skipped analyze_events."
fi

echo "  ROOT: $HITS_ROOT"
echo "  NPZ:  $NPZ_PATH"
