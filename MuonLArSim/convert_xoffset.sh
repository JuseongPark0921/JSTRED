#!/bin/bash
# edit 20250730 — local paths for /home/icarus/NeutrinoLAB (icarus)
# Optional: FLOW_SELECTED=/path/to/... ./convert_xoffset.sh

set -euo pipefail
MUON_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Default: place or symlink the FLOW file under NeutrinoLAB/data (see data/ndlar_shared/README.md)
FLOW_SELECTED="${FLOW_SELECTED:-/home/icarus/NeutrinoLAB/data/ndlar_shared/data_reflowv5_20250722/packet-0050015-2024_07_08_13_37_49_CDT.FLOW_selected.hdf5}"
CSV_IN="${MUON_DIR}/build/mu_3p00GeV_nt_MuonSteps.csv"
OUTDIR="${MUON_DIR}/build"
PYTHON="${PYTHON:-python3}"

cd "$MUON_DIR"

# xoffset 1.0
"$PYTHON" convert.py --hdf5_source "$FLOW_SELECTED" \
       --eventid_as_runid --xoffset 1.0 \
       "$CSV_IN" \
       "${OUTDIR}/pgun_mu_3GeV_2mm_xoffset_1p0cm.hdf5"

# xoffset 2.0
"$PYTHON" convert.py --hdf5_source "$FLOW_SELECTED" \
       --eventid_as_runid --xoffset 2.0 \
       "$CSV_IN" \
       "${OUTDIR}/pgun_mu_3GeV_2mm_xoffset_2p0cm.hdf5"

# xoffset 0.5
"$PYTHON" convert.py --hdf5_source "$FLOW_SELECTED" \
       --eventid_as_runid --xoffset 0.5 \
       "$CSV_IN" \
       "${OUTDIR}/pgun_mu_3GeV_2mm_xoffset_0p5cm.hdf5"
