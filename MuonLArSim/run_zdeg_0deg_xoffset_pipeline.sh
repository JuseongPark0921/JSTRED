#!/usr/bin/env bash
# =============================================================================
# 0° (zdeg) muon pipeline with x-offset scan: Geant4 → convert_angled → TRED →
# many_muons → ROOT → analyze_events (per offset).
#
# Same workflow as run_zdeg_*_full.sh, but runs convert_angled with --xoffset
# for each value in XOFFSETS (drift / lifetime proxy).
# Default scan: 0, 3, 5, 7 cm (set XOFFSETS=... to change).
#
# Usage (from MuonLArSim/):
#   ./run_zdeg_0deg_xoffset_pipeline.sh
#   # Default XOFFSETS is 0 3 5 7 cm only. Override if needed:
#   GEANT_DIR=zdeg_3cm XOFFSETS="0 1 2" ./run_zdeg_0deg_xoffset_pipeline.sh
#   SKIP_GEANT4=1 XOFFSETS="5 7" ./run_zdeg_0deg_xoffset_pipeline.sh   # reuse CSVs
#
# Env:
#   GEANT_DIR   Output dir under MuonLArSim (default: center) — must contain zdeg CSVs after Geant4
#   ENERGY      GeV (default: 3.0)
#   N_RUNS      beamOn per io_group (default: 30)
#   DIST_CM     optional: distance from anode in cm (omit = detector center, like prepare_pgun_angled)
#   XOFFSETS    space-separated cm offsets (default: 0 3 5 7)
#   SKIP_GEANT4 if 1, skip macro generation + MuonLArSim (reuse existing CSVs)
#   TRED_CONFIG YAML for fullsim (default: tests/playground/angled_config.yaml)
#   XOFFSET_ROOT  Base dir for all xoffset pipeline outputs (default: .../JS/analysis/output/xoffset)
#   DATAS_DIR     npz / hits&effq hdf5 / root (default: $XOFFSET_ROOT/datas)
#
# Default layout under tred/JS/analysis/output/xoffset/:
#   segments/     muon_*_zdeg_xoff*.hdf5 (convert_angled)
#   datas/        *_muon_TREDsim.npz, *_hits.hdf5, *_effq.hdf5, *.root
#   <RUN_BASE>/   analyze_events PNGs (one folder per xoffset)
#
# Requires: CUDA for tred fullsim; uv; python3
# =============================================================================
set -euo pipefail

LAB_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
MUON_DIR="$LAB_ROOT/MuonLArSim"
TRED_DIR="$LAB_ROOT/tred"
ANALYSIS_DIR="$TRED_DIR/JS/analysis"
XOFFSET_ROOT="${XOFFSET_ROOT:-$ANALYSIS_DIR/output/xoffset}"
DATAS_DIR="${DATAS_DIR:-$XOFFSET_ROOT/datas}"
SEGMENTS_DIR="${SEGMENTS_DIR:-$XOFFSET_ROOT/segments}"
OUT_ROOT_BASE="${OUT_ROOT_BASE:-$XOFFSET_ROOT}"

GEANT_DIR="${GEANT_DIR:-center}"
ENERGY="${ENERGY:-3.0}"
N_RUNS="${N_RUNS:-30}"
DIST_CM="${DIST_CM:-}"
XOFFSETS="${XOFFSETS:-0 3 5 7}"
SKIP_GEANT4="${SKIP_GEANT4:-0}"
TRED_CONFIG="${TRED_CONFIG:-tests/playground/angled_config.yaml}"

ESTR=$(python3 -c "import sys; print(f'{float(sys.argv[1]):.2f}'.replace('.','p'))" "$ENERGY")

x_to_tag() {
  python3 -c "import sys; x=float(sys.argv[1]); print('0p0' if x==0 else (('m'+str(abs(x)).replace('.','p')) if x<0 else str(abs(x)).replace('.','p')))" "$1"
}

echo "=== Config: GEANT_DIR=$GEANT_DIR ENERGY=$ENERGY N_RUNS=$N_RUNS DIST_CM=${DIST_CM:-<center>} XOFFSETS=$XOFFSETS ==="

if [[ "$SKIP_GEANT4" != "1" ]]; then
  echo "=== 1. Generate 0° (zdeg) macros (+ other angles in same files as prepare_pgun_angled) ==="
  cd "$MUON_DIR"
  mkdir -p "$GEANT_DIR"
  if [[ -n "$DIST_CM" ]]; then
    python3 prepare_pgun_angled.py "$ENERGY" "$GEANT_DIR" "$N_RUNS" "$DIST_CM"
  else
    python3 prepare_pgun_angled.py "$ENERGY" "$GEANT_DIR" "$N_RUNS"
  fi

  echo "=== 2. Run MuonLArSim (Geant4) — zdeg only ==="
  ./MuonLArSim "$GEANT_DIR/pgun_mu_zdeg_${ESTR}GeV.mac"
else
  echo "=== 1–2. SKIP_GEANT4=1: using existing CSVs under $MUON_DIR/$GEANT_DIR ==="
  cd "$MUON_DIR"
fi

mkdir -p "$XOFFSET_ROOT" "$DATAS_DIR" "$SEGMENTS_DIR" "$OUT_ROOT_BASE"
echo "=== Output root: $XOFFSET_ROOT (segments/, datas/, <run>/) ==="

GEANT_TAG="$(basename "$GEANT_DIR")"

for xoff in $XOFFSETS; do
  TAG="$(x_to_tag "$xoff")"
  H5_NAME="muon_${GEANT_TAG}_zdeg_xoff${TAG}.hdf5"
  H5_PATH="$SEGMENTS_DIR/$H5_NAME"
  RUN_BASE="${GEANT_TAG}_zdeg_xoff${TAG}"
  NPZ_PATH="$DATAS_DIR/${RUN_BASE}_muon_TREDsim.npz"

  echo ""
  echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
  echo "=== xoffset = ${xoff} cm (tag=${TAG}) ==="
  echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"

  echo "=== 3. CSV → HDF5 (convert_angled --xoffset) ==="
  cd "$MUON_DIR"
  python3 convert_angled.py "$GEANT_DIR" "zdeg" "$H5_PATH" --xoffset "$xoff"

  echo "=== 4. tred fullsim ==="
  cd "$TRED_DIR"
  uv run tred -c "$TRED_CONFIG" fullsim \
    -i "$H5_PATH" \
    -o "$NPZ_PATH"

  echo "=== 5. many_muons: hits / effq HDF5 ==="
  cd "$TRED_DIR/2x2_ql"
  uv run python filter_mc_events/many_muons.py "$NPZ_PATH" "$DATAS_DIR" hits
  uv run python filter_mc_events/many_muons.py "$NPZ_PATH" "$DATAS_DIR" effq

  HITS_H5="$DATAS_DIR/${RUN_BASE}_muon_TREDsim_hits.hdf5"
  EFFQ_H5="$DATAS_DIR/${RUN_BASE}_muon_TREDsim_effq.hdf5"
  HITS_ROOT="$DATAS_DIR/${RUN_BASE}_muon_TREDsim_hits.root"
  EFFQ_ROOT="$DATAS_DIR/${RUN_BASE}_muon_TREDsim_effq.root"

  echo "=== 6. HDF5 → ROOT ==="
  python3 filter_mc_events/tredsim_to_root.py "$HITS_H5" "$HITS_ROOT"
  python3 filter_mc_events/tredsim_to_root.py "$EFFQ_H5" "$EFFQ_ROOT"

  OUT_SUB="$OUT_ROOT_BASE/${RUN_BASE}"
  mkdir -p "$OUT_SUB"

  echo "=== 7. analyze_events → $OUT_SUB ==="
  cd "$TRED_DIR/2x2_ql"
  uv run python ../JS/analysis/analyze_events.py "$HITS_ROOT" "$EFFQ_ROOT" \
    --output "$OUT_SUB" \
    --effq-merge \
    --per-io-group

  echo "Done xoffset=${xoff} cm. Plots: $OUT_SUB"
done

echo ""
echo "All offsets finished."
echo "  Root:     $XOFFSET_ROOT"
echo "  Segments: $SEGMENTS_DIR"
echo "  Data:     $DATAS_DIR"
echo "  Plots:    $OUT_ROOT_BASE/${GEANT_TAG}_zdeg_xoff*/"
