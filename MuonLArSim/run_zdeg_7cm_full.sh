#!/bin/bash
# Full pipeline: 7cm from anode, 0° tracks → MuonLArSim → tred → analysis
# Requires: NVIDIA GPU (CUDA) for tred fullsim
#
# Usage: ./run_zdeg_7cm_full.sh
# Or run steps manually; paths are relative to NeutrinoLAB/tred
#
# Note: If "GPU access blocked by the operating system" (e.g. in Cursor sandbox),
#       run the tred step with full permissions or from a regular terminal.

set -e
LAB_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
MUON_DIR="$LAB_ROOT/MuonLArSim"
TRED_DIR="$LAB_ROOT/tred"
DATAS_DIR="$TRED_DIR/JS/datas/angled_tests"
OUT_Z="zdeg_7cm"

echo "=== 1. Generate 7cm/0deg macros ==="
cd "$MUON_DIR"
python3 prepare_pgun_angled.py 3.0 "$OUT_Z" 30 7

echo "=== 2. Run MuonLArSim (Geant4) ==="
./MuonLArSim "$OUT_Z/pgun_mu_zdeg_3p00GeV.mac"

echo "=== 3. Convert CSV → HDF5 ==="
python3 convert_angled.py "$OUT_Z" "zdeg" "$OUT_Z/muon_${OUT_Z}.hdf5"

echo "=== 4. tred fullsim (CUDA) ==="
cd "$TRED_DIR"
uv run tred -c tests/playground/angled_config.yaml fullsim \
  -i "$MUON_DIR/$OUT_Z/muon_${OUT_Z}.hdf5" \
  -o "$DATAS_DIR/${OUT_Z}_muon_TREDsim.npz"

echo "=== 5. many_muons: npz → hits/effq HDF5 ==="
cd "$TRED_DIR/2x2_ql"
uv run python filter_mc_events/many_muons.py "$DATAS_DIR/${OUT_Z}_muon_TREDsim.npz" "$DATAS_DIR" hits
uv run python filter_mc_events/many_muons.py "$DATAS_DIR/${OUT_Z}_muon_TREDsim.npz" "$DATAS_DIR" effq

echo "=== 6. HDF5 → ROOT ==="
python3 filter_mc_events/tredsim_to_root.py "$DATAS_DIR/${OUT_Z}_muon_TREDsim_hits.hdf5" "$DATAS_DIR/${OUT_Z}_muon_TREDsim_hits.root"
python3 filter_mc_events/tredsim_to_root.py "$DATAS_DIR/${OUT_Z}_muon_TREDsim_effq.hdf5" "$DATAS_DIR/${OUT_Z}_muon_TREDsim_effq.root"

echo "=== 7. Analysis ==="
uv run python ../JS/analysis/analyze_events.py \
  "$DATAS_DIR/${OUT_Z}_muon_TREDsim_hits.root" \
  "$DATAS_DIR/${OUT_Z}_muon_TREDsim_effq.root" --per-io-group

echo "Done. Plots in: $TRED_DIR/JS/analysis/output/"
