# Lifetime study (x-offset scan) — workflow

## End-to-end: 0° (zdeg) muons + xoffset scan

`run_zdeg_0deg_xoffset_pipeline.sh` runs **prepare_pgun_angled → MuonLArSim (zdeg macro only in step 2) → `convert_angled.py --xoffset` → TRED → many_muons → ROOT → `analyze_events`** for each offset in `XOFFSETS`.

```bash
cd /path/to/NeutrinoLAB/tred/MuonLArSim
chmod +x run_zdeg_0deg_xoffset_pipeline.sh
# center, offsets 0 / 3 / 5 / 7 cm (override: XOFFSETS="...")
./run_zdeg_0deg_xoffset_pipeline.sh
# 3 cm from anode, reuse CSVs, only 1 cm offset
SKIP_GEANT4=1 GEANT_DIR=zdeg_3cm XOFFSETS="1.0" ./run_zdeg_0deg_xoffset_pipeline.sh
```

Outputs (default) all under **`tred/JS/analysis/output/xoffset/`**:
- **`segments/`** — `muon_*_zdeg_xoff*.hdf5` from `convert_angled`
- **`datas/`** — `*_muon_TREDsim.npz`, `*_hits.hdf5`, `*_effq.hdf5`, `*.root`
- **`<RUN_BASE>/`** — `analyze_events` plots (one folder per xoffset)

Override: `XOFFSET_ROOT`, `DATAS_DIR`, `SEGMENTS_DIR`, or `OUT_ROOT_BASE`.  
`convert_angled` / `convert_pgun` accept **`--xoffset`** (cm), same drift convention as `convert.py`.

---

# Lifetime study (x-offset scan) — workflow (FLOW file mode)

**Goal:** Same Geant4 energy deposition / track sample, but **shift drift position in x** to mimic different effective drift / lifetime before TRED. Then rerun TRED and `analyze_events` (hit Q / totQ).

**English:** This is the “Effects from lifetime” checklist: fixed distance to anode → **x shift** → TRED → analysis.

---

## 1. What `convert.py` does (L69–112)

- Reads CSV from MuonLArSim (`x_start`, `x_end`, …).
- Assigns each segment to a TPC `border` and a drift **`direction`** ±1 along x.
- If **`xoffset`** is set:  
  `x_start`, `x_end` **+= xoffset × direction** (per segment).

So one **physical** track can be **re-sampled at different x** without re-running Geant4.

---

## 2. `convert_xoffset.sh` (local: icarus)

Script uses **`MUON_DIR`** = this repo’s `MuonLArSim/`, **`build/`** under it for CSV + HDF5 outputs, and default **`FLOW_SELECTED`** =  
`/home/icarus/NeutrinoLAB/data/ndlar_shared/data_reflowv5_20250722/packet-0050015-2024_07_08_13_37_49_CDT.FLOW_selected.hdf5`  
(symlink or copy the real file — see `/home/icarus/NeutrinoLAB/data/ndlar_shared/README.md`).  
Override: `FLOW_SELECTED=/other/path.hdf5 ./convert_xoffset.sh`

---

## 3. Pipeline after HDF5

For **each** `*_xoff*.hdf5`:

1. **TRED fullsim** — same YAML as usual (e.g. `tred/tests/playground/angled_config.yaml` or `for_2x2/config_for_pgun_mu_only.yaml`).
2. **many_muons** → hits / effq HDF5.
3. **tredsim_to_root.py** → ROOT.
4. **`analyze_events.py`** — compare `*_hits_vs_effq_hist_Q.png` / `*_totQ.png` across offsets.

Store outputs in **separate folders** per offset (e.g. `output/lifetime_xoff0/`, `output/lifetime_xoff-1/`) or encode offset in filenames.

---

## 4. Angled / multi-CSV runs (`convert_angled.py`)

`convert_angled.py` uses `convert_pgun.py`, which **does not** expose `xoffset` yet. Options:

- Run **`convert.py`** per run CSV if you have a single file, or
- Add `xoffset` to `convert_pgun` / `convert_angled` (same logic as `convert.py`) — follow-up task.

---

## 5. Reference links (upstream)

- `convert.py` xoffset: [yszhang95/MuonLArSim `convert.py` L69+](https://github.com/yszhang95/MuonLArSim/blob/f3510ef992685699c2b936688b8c79981adf3d3c/convert.py#L69)
- `convert_xoffset.sh`: [same repo](https://github.com/yszhang95/MuonLArSim/blob/main/convert_xoffset.sh#L17) — this repo adds a local equivalent.

---

## 한국어 요약

1. Geant4로 **한 번** CSV 생성 (anode 거리 고정).
2. **`convert_xoffset.sh`**로 **같은 CSV**에 여러 **xoffset(cm)** 적용 → HDF5 여러 개.
3. 각 HDF5마다 **TRED → many_muons → ROOT → analyze_events**.
4. offset별 **hit Q / totQ** 플롯을 비교하면 lifetime(유효 drift) 효과를 볼 수 있음.
