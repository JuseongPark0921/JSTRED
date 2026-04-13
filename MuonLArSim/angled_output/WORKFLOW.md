# Angled Muon TRED → Analysis Workflow

이 문서는 angled muon 시뮬레이션(MuonLArSim + TRED)부터 분석 및 플롯까지의 전체 파이프라인을 정리합니다.

---

## 개요

```
prepare_pgun_angled  →  Geant4 (MuonLArSim)  →  convert_angled  →  HDF5 (segments)
         ↓                        ↓                    ↓
    macro 생성              edep-sim 실행           CSV → HDF5
                                                                         ↓
                                                    TRED sim (npz)  →  many_muons (hits/effq HDF5)
                                                                         ↓
                                                              tredsim_to_root (ROOT)
                                                                         ↓
                                                                  analyze_events (plots)
```

---

## 1. prepare_pgun_angled.py: Geant4 macro 생성

**경로**: `MuonLArSim/prepare_pgun_angled.py`

- io_group 기하 정보로 입사 각도별 particle gun macro 생성
- 각도: 0°, 30°, 60°, 90° (anode 평면 기준)
- 0°: direction (0, 0.5, 0.5) 정규화

**사용법**:
```bash
cd MuonLArSim
python3 prepare_pgun_angled.py [energy] [output_dir] [n_runs]
# energy: GeV (default 3.0)
# output_dir: macro 출력 디렉터리 (default .)
# n_runs: io_group당 입사 수 (default 30)
```

**예시**:
```bash
python3 prepare_pgun_angled.py 3.0 angled_output 30
```

**출력**: `pgun_mu_{0,30,60,90}deg_3p00GeV.mac` (8 io_groups × 30 muons per angle)

---

## 2. MuonLArSim (Geant4): 입사 각도 뮤온 생성

**디렉터리**: `MuonLArSim/`

| 파일 | 역할 |
|------|------|
| `pgun_mu_60deg_3p00GeV.mac` | Geant4 macro (30 muons × 8 io_groups) |
| `convert_angled.py` | Geant4 CSV 출력 → HDF5 segments |
| `convert_pgun.py` | CSV → HDF5 변환 (내부 사용) |

**예시**:
```bash
# 1) Geant4 실행 (macro)
cd MuonLArSim
/path/to/edep-sim angled_output/pgun_mu_60deg_3p00GeV.mac

# 2) CSV → HDF5
python convert_angled.py angled_output "60deg" angled_output/muon_60deg.hdf5
```

**출력**: `muon_60deg.hdf5` (segments: event_id, io_group, x, y, z, …)

---

## 3. TRED 시뮬레이션

**디렉터리**: `tred/`

- HDF5 segments를 입력으로 TRED response 시뮬레이션 수행
- 출력: `*.npz` (waveforms)

**출력 예**: `60deg_muon_TREDsim.npz`

---

## 4. many_muons.py: npz → hits/effq HDF5

**경로**: `tred/2x2_ql/filter_mc_events/many_muons.py`

- npz에서 `hits`, `effq` 데이터 추출
- io_group, event_id, position, charge 등 포함

**예시**:
```bash
cd tred/2x2_ql
uv run python filter_mc_events/many_muons.py ../JS/datas/angled_tests/60deg_muon_TREDsim.npz ../JS/datas/angled_tests/ hits
uv run python filter_mc_events/many_muons.py ../JS/datas/angled_tests/60deg_muon_TREDsim.npz ../JS/datas/angled_tests/ effq
```

**출력**:  
- `60deg_muon_TREDsim_hits.hdf5`  
- `60deg_muon_TREDsim_effq.hdf5`

---

## 5. tredsim_to_root.py: HDF5 → ROOT

**경로**: `tred/2x2_ql/filter_mc_events/tredsim_to_root.py`

- hits/effq HDF5를 ROOT TTree로 변환
- track length 기반 거리(`distances`) 계산
- track selection 없음 (angled muon용)

**예시**:
```bash
cd tred/2x2_ql
uv run tredsim_to_root.py ../JS/datas/angled_tests/60deg_muon_TREDsim_hits.hdf5 ../JS/datas/angled_tests/60deg_muon_TREDsim_hits.root
uv run tredsim_to_root.py ../JS/datas/angled_tests/60deg_muon_TREDsim_effq.hdf5 ../JS/datas/angled_tests/60deg_muon_TREDsim_effq.root
```

**출력 ROOT 구조**:
- `selected_data/hits`: event_id, io_group, x, y, z, Q, totQ, t_drift, ...
- `selected_data/distances`: distance (track length per event)

---

## 6. analyze_events.py: ROOT → 플롯

**경로**: `tred/tred/JS/analysis/analyze_events.py`

### 6.1 io_group 보정

- 홀수: 그대로 (1→1, 3→3, ...)
- 짝수: +2 (0→2, 2→4, ...)

### 6.2 분석 1: Q 히스토그램

- **입력**: hits ROOT
- **내용**: io_group 1–8 + 전체 Q 분포
- **정규화**: `1 / sum(distance)` (track length 기준)
- **출력**: `{angle}_Q_io_group_{1..8}.png`, `{angle}_Q_all.png`

### 6.3 분석 2: effq 그룹 비교

- **pixel**: `(y, z, io_group)`
- **effq 기준 분류**:
  - **Group A**: effq totQ ≥ 5
  - **Group B**: effq totQ < 5
- **매칭**: hits ↔ effq를 `(event_id, io_group, y, z)`로 병합
- **플롯**:
  - hit totQ: bin 상단 가로선 + Poisson √N 에러바
  - effq: step histogram (얇은 선)
- **Group B 전용**: bin 범위 [0, 10], x축 상한 10

**예시**:
```bash
cd tred/2x2_ql
uv run python ../JS/analysis/analyze_events.py \
  ../JS/datas/angled_tests/60deg_muon_TREDsim_hits.root \
  ../JS/datas/angled_tests/60deg_muon_TREDsim_effq.root
```

**옵션**:
| 옵션 | 의미 |
|------|------|
| `--no-io-group-correction` | io_group 보정 생략 |
| `--no-norm-by-l` | track length 대신 density 정규화 |
| `--per-io-group` | All 플롯에 io_group별 플롯 추가 |

**출력**:
- `60deg_effq_group_A.png` – Group A (effq totQ ≥ 5)
- `60deg_effq_group_B.png` – Group B (effq totQ < 5, x축 0–10)
- `60deg_effq_group_all.png` – 전체
- `60deg_effq_group_all_io_group_{1..8}.png` – `--per-io-group` 사용 시

---

## 전체 예시 (60deg)

```bash
# 0) prepare_pgun_angled: Geant4 macro 생성
cd MuonLArSim
python3 prepare_pgun_angled.py 3.0 angled_output 30

# 1) MuonLArSim (Geant4) → HDF5
#    edep-sim angled_output/pgun_mu_60deg_3p00GeV.mac 실행 후 CSV 생성
# 2) convert_angled: CSV → HDF5
#    python convert_angled.py angled_output "60deg" angled_output/muon_60deg.hdf5
# 3) TRED simulation (npz 생성)
# 4) many_muons: npz → hits/effq HDF5
uv run python tred/2x2_ql/filter_mc_events/many_muons.py \
  tred/tred/JS/datas/angled_tests/60deg_muon_TREDsim.npz \
  tred/tred/JS/datas/angled_tests/ hits
uv run python tred/2x2_ql/filter_mc_events/many_muons.py \
  tred/tred/JS/datas/angled_tests/60deg_muon_TREDsim.npz \
  tred/tred/JS/datas/angled_tests/ effq

# 5) HDF5 → ROOT
uv run python tred/2x2_ql/filter_mc_events/tredsim_to_root.py \
  tred/tred/JS/datas/angled_tests/60deg_muon_TREDsim_hits.hdf5 \
  tred/tred/JS/datas/angled_tests/60deg_muon_TREDsim_hits.root
uv run python tred/2x2_ql/filter_mc_events/tredsim_to_root.py \
  tred/tred/JS/datas/angled_tests/60deg_muon_TREDsim_effq.hdf5 \
  tred/tred/JS/datas/angled_tests/60deg_muon_TREDsim_effq.root

# 6) 분석
cd tred/2x2_ql
uv run python ../JS/analysis/analyze_events.py \
  ../JS/datas/angled_tests/60deg_muon_TREDsim_hits.root \
  ../JS/datas/angled_tests/60deg_muon_TREDsim_effq.root --per-io-group
```

**출력 디렉터리**: `tred/tred/JS/analysis/output/`
