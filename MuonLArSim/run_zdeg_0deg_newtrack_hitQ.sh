#!/usr/bin/env bash
# =============================================================================
# New 0° (zdeg) muon track → Geant4 → TRED → many_muons → ROOT → analyze_events
# (hit Q plots: *_Q_*.png, hitQ_all_vs_B.png, etc.)
#
# Usage (from MuonLArSim/):
#   chmod +x run_zdeg_0deg_newtrack_hitQ.sh
#   ./run_zdeg_0deg_newtrack_hitQ.sh
#
# Env (optional):
#   RUN_TAG     Subdir under MuonLArSim + datas prefix (default: 0deg_zdeg_track_YYYYMMDD_HHMMSS)
#               Use a name starting with 0deg so analyze_events plot prefixes match other 0° runs.
#   ENERGY      GeV (default: 3.0)
#   N_RUNS      beamOn per io_group (default: 30)
#   DIST_CM     distance from anode in cm (default: 3, same as run_zdeg_3cm_full.sh)
#   SKIP_GEANT4 if 1, skip macros + MuonLArSim (reuse CSVs in RUN_TAG dir)
#   SKIP_TRED   if 1, skip tred fullsim + many_muons + root (reuse npz/hdf5)
#   DATAS_DIR   Where npz/hdf5/root land (default: tred/JS/datas/angled_tests)
#   PLOT_OUT    analyze_events output dir (default: tred/JS/analysis/output/hitQ_<RUN_TAG>)
#   TRED_CONFIG fullsim YAML (default: tests/playground/angled_config.yaml)
#
# Requires: CUDA for tred fullsim; uv; python3; Geant4 MuonLArSim binary ./MuonLArSim
# =============================================================================
set -euo pipefail

LAB_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
MUON_DIR="$LAB_ROOT/MuonLArSim"
TRED_DIR="$LAB_ROOT/tred"
DATAS_DIR="${DATAS_DIR:-$TRED_DIR/JS/datas/angled_tests}"

RUN_TAG="${RUN_TAG:-0deg_zdeg_track_$(date +%Y%m%d_%H%M%S)}"
ENERGY="${ENERGY:-3.0}"
N_RUNS="${N_RUNS:-30}"
DIST_CM="${DIST_CM:-3}"
SKIP_GEANT4="${SKIP_GEANT4:-0}"
SKIP_TRED="${SKIP_TRED:-0}"
TRED_CONFIG="${TRED_CONFIG:-tests/playground/angled_config.yaml}"
# Sanitize RUN_TAG for folder name (slashes etc.)
_SAFE_TAG="${RUN_TAG//[^A-Za-z0-9._-]/_}"
PLOT_OUT="${PLOT_OUT:-$TRED_DIR/JS/analysis/output/hitQ_${_SAFE_TAG}}"

OUT_Z="$RUN_TAG"
NPZ_NAME="${OUT_Z}_muon_TREDsim.npz"
HITS_H5="${DATAS_DIR}/${OUT_Z}_muon_TREDsim_hits.hdf5"
EFFQ_H5="${DATAS_DIR}/${OUT_Z}_muon_TREDsim_effq.hdf5"
HITS_ROOT="${DATAS_DIR}/${OUT_Z}_muon_TREDsim_hits.root"
EFFQ_ROOT="${DATAS_DIR}/${OUT_Z}_muon_TREDsim_effq.root"

echo "=== zdeg 0° new track → hit Q plots ==="
echo "    RUN_TAG=$RUN_TAG  ENERGY=$ENERGY  N_RUNS=$N_RUNS  DIST_CM=$DIST_CM"
echo "    DATAS_DIR=$DATAS_DIR"
echo "    PLOT_OUT=$PLOT_OUT"
echo ""

mkdir -p "$MUON_DIR/$OUT_Z" "$DATAS_DIR" "$PLOT_OUT"

if [[ "$SKIP_GEANT4" != "1" ]]; then
  echo "=== 1. Macros (prepare_pgun_angled: zdeg + angles, ${DIST_CM} cm from anode) ==="
  cd "$MUON_DIR"
  python3 prepare_pgun_angled.py "$ENERGY" "$OUT_Z" "$N_RUNS" "$DIST_CM"

  echo "=== 2. MuonLArSim (Geant4) — zdeg macro only ==="
  ESTR=$(python3 -c "import sys; print(f'{float(sys.argv[1]):.2f}'.replace('.','p'))" "$ENERGY")
  ./MuonLArSim "$OUT_Z/pgun_mu_zdeg_${ESTR}GeV.mac"

  echo "=== 3. CSV → HDF5 ==="
  python3 convert_angled.py "$OUT_Z" "zdeg" "$OUT_Z/muon_${OUT_Z}.hdf5"
else
  echo "=== 1–3. SKIP_GEANT4=1: reuse $MUON_DIR/$OUT_Z/muon_${OUT_Z}.hdf5 ==="
fi

if [[ "$SKIP_TRED" != "1" ]]; then
  echo "=== 4. tred fullsim (CUDA) ==="
  cd "$TRED_DIR"
  uv run tred -c "$TRED_CONFIG" fullsim \
    -i "$MUON_DIR/$OUT_Z/muon_${OUT_Z}.hdf5" \
    -o "$DATAS_DIR/$NPZ_NAME"

  echo "=== 5. many_muons: npz → hits / effq HDF5 ==="
  cd "$TRED_DIR/2x2_ql"
  uv run python filter_mc_events/many_muons.py "$DATAS_DIR/$NPZ_NAME" "$DATAS_DIR" hits
  uv run python filter_mc_events/many_muons.py "$DATAS_DIR/$NPZ_NAME" "$DATAS_DIR" effq

  echo "=== 6. HDF5 → ROOT ==="
  python3 filter_mc_events/tredsim_to_root.py "$HITS_H5" "$HITS_ROOT"
  python3 filter_mc_events/tredsim_to_root.py "$EFFQ_H5" "$EFFQ_ROOT"
else
  echo "=== 4–6. SKIP_TRED=1: reuse existing npz/hdf5/root under $DATAS_DIR (${OUT_Z}_*) ==="
fi

echo "=== 7. analyze_events (hit Q + effq plots) → $PLOT_OUT ==="
cd "$TRED_DIR/2x2_ql"
uv run python ../JS/analysis/analyze_events.py \
  "$HITS_ROOT" \
  "$EFFQ_ROOT" \
  --output "$PLOT_OUT"

echo ""
echo "Done."
echo "  ROOT:  $HITS_ROOT"
echo "  Plots: $PLOT_OUT"
echo "  (e.g. 0deg_Q_all.png, 0deg_hitQ_all_vs_B.png — prefix from 0deg in filename)"
