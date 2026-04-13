# NeutrinoLAB tred 워크플로우 매뉴얼

이 매뉴얼은 `tred` 디렉토리에서 수행하는 2x2 LArTPC 뮤온 시뮬레이션 및 분석 워크플로우를 정리한 것입니다.

---

## 목차

1. [개요](#1-개요)
2. [디렉토리 구조](#2-디렉토리-구조)
3. [MC 데이터 준비 워크플로우](#3-mc-데이터-준비-워크플로우)
4. [실측 데이터 준비 워크플로우](#4-실측-데이터-준비-워크플로우)
5. [분석 및 플롯](#5-분석-및-플롯)
6. [주요 스크립트 참조](#6-주요-스크립트-참조)
7. [TRED 설정](#7-tred-설정)
8. [데이터 형식 요약](#8-데이터-형식-요약)

---

## 1. 개요

이 프로젝트는 **TRED**(3차원 검출기 응답 시뮬레이션)를 사용하여 액체 아르곤 시간투영 챔버(LArTPC)에서의 뮤온 시뮬레이션 및 분석을 수행합니다.

- **MuonLArSim**: Geant4 기반 뮤온 입자건(Particle Gun) 시뮬레이션
  - cmake 필요. `cmake .` 사용 권장 (build 디렉토리 생성 없이) 
  - `git clone git@github.com:yszhang95/MuonLArSim.git`
- **TRED**: ionization → drift → convolution → readout 파이프라인 시뮬레이션
  - `git clone git@github.com:yszhang95/tred.git -b 2x2_scaleq_playground`
- **filter_mc_events**: MC/Data 이벤트 필터링, 변환, 시각화
  - `git clone -b mc https://github.com/yszhang95/2x2_ql.git`

---

## 2. 디렉토리 구조

```
tred/
├── MuonLArSim/              # Geant4 뮤온 시뮬레이션
│   ├── prepare.py           # HDF5 → mac 파일 생성
│   ├── prepare_macs.sh      # run_list.txt 기반 mac 생성 배치
│   ├── convert.py           # CSV → HDF5 변환 (Geant4 출력)
│   ├── merge.py             # convert 출력 HDF5 병합
│   ├── run_list.txt         # 입력 HDF5 파일 목록
│   └── 0209_data/           # 시뮬레이션 출력 예시
└── tred/
    ├── 2x2_ql/filter_mc_events/   # MC 이벤트 필터링 & 분석
    │   ├── filter_data.py         # HDF5 → ROOT 변환
    │   ├── many_muons.py          # NPZ → HDF5 변환
    │   ├── pick_pgun2.py          # pgun 이벤트 병합
    │   ├── merge.py               # 트랙 병합 (Data용)
    │   ├── preprocessing/         # track_selection 등
    │   ├── k3d_display/           # HDF5 3D 시각화
    │   ├── scripts/               # 배치 실행, draw_totQ_totN.C
    │   └── plots/                 # ROOT 플롯 스크립트
    ├── src/tred/                 # TRED 코어 소스
    └── tests/playground/         # TRED 설정 (config YAML)
```

---

## 3. MC 데이터 준비 워크플로우

### 3.1 트랙 선택 (사전 단계)

웹(ndlar_flow)에서 가져온 `packet-*.FLOW.hdf5` 파일을 `preprocessing/track_selection.py`로 변환하여 트랙 선택 HDF5를 생성합니다.

https://portal.nersc.gov/project/dune/data/2x2/nearline/flowed_charge/REFLOW/v9/flow/beam/july10_2024/nominal_hv/

FLOW 파일명의 시간 정보(YYYY_MM_DD_HH_MM)를 `--foutpath`에 활용하여 출력을 구분합니다.

```bash
cd /home/icarus/NeutrinoLAB/tred/tred/2x2_ql/filter_mc_events

uv run python preprocessing/track_selection.py \
  /path/to/packet-XXXXXXX-YYYY_MM_DD_HH_MM_TT_CDT.FLOW.hdf5 \
  --foutpath packet-XXXXXXX-YYYY_MM_DD_HH_MM_TT_CDT_trackselected.hdf5
```

- 입력: `packet-*.FLOW.hdf5`
- 출력: `--foutpath`로 지정 (예: `*_trackselected.hdf5`)
- 상세: `preprocessing/track_selection_workflow.md`

---

### 3.2 Particle Gun 시뮬레이션 (MuonLArSim)

#### 3.2.1 mac 파일 생성

```bash
cd /home/icarus/NeutrinoLAB/tred/MuonLArSim

# run_list.txt에 3.1 트랙 선택 HDF5 경로 작성
./prepare_macs.sh
# 또는: python3 prepare.py <input.hdf5>
```

- 출력: `{odir}/pgun_mu_{energy}GeV.mac`

#### 3.2.2 Geant4 실행 → CSV

```bash
cd build
./MuonLArSim /path/to/pgun_mu_3p00GeV.mac
```

- 출력: `run_{id}_mu_{energy}_nt_MuonSteps.csv`

#### 3.2.3 CSV → HDF5 변환 (convert.py)

```bash
cd /home/icarus/NeutrinoLAB/tred/MuonLArSim

python3 convert.py --eventid_as_runid \
  --hdf5_source /path/to/trackselection.hdf5 \
  build/0209_trackselection/mu_3p00GeV_nt_MuonSteps.csv \
  0209_run_muonsteps.hdf5
```

- 출력: event당 `{h5out}_event_id{id}.hdf5`

#### 3.2.4 HDF5 병합 (merge.py)

```bash
cd /home/icarus/NeutrinoLAB/tred/MuonLArSim

python3 merge.py -n 100 \
  --pat ".*event_id(\d+).*\.hdf5$" \
  output_merged.hdf5 \
  path/to/*_event_id*.hdf5
```

- 출력: `segments` 포함 단일 HDF5 (TRED 입력용)

---

### 3.3 TRED 시뮬레이션 (fullsim)

```bash
cd /home/icarus/NeutrinoLAB/tred/tred

uv run tred -c config.yaml fullsim -i merged.hdf5 -o output.npz
```

- 설정: `tests/playground/for_2x2/config_for_pgun_mu_*.yaml`
- 출력: `effq_tpcX_batchY`, `hits_tpcX_batchY`

---

### 3.4 NPZ → HDF5 변환 (many_muons.py)

**hits와 effq 둘 다 실행**합니다.

```bash
cd /home/icarus/NeutrinoLAB/tred/tred/2x2_ql/filter_mc_events

uv run python many_muons.py /path/to/output.npz /path/to/output_dir hits
uv run python many_muons.py /path/to/output.npz /path/to/output_dir effq
```

- 출력: `{basename}_hits.hdf5`, `{basename}_effq.hdf5`

---

### 3.5 이벤트 병합 (pick_pgun2.py)

```bash
cd /home/icarus/NeutrinoLAB/tred/tred/2x2_ql/filter_mc_events

python3 pick_pgun2.py source pgun out_hits.hdf5
python3 pick_pgun2.py --no_sel --dtype effq source pgun out_effq.hdf5
```

| 인자 | 설명 |
|------|------|
| `source` | 트랙 선택 HDF5 (3.1 결과) |
| `pgun` | many_muons.py 출력 (`*_hits.hdf5`, `*_effq.hdf5`) |
| `out` | 출력 파일명 (반드시 `hits.hdf5` 또는 `effq.hdf5` 포함) |

---

### 3.6 HDF5 → ROOT 변환 (filter_data)

**filter_data.py**로 다음 세 HDF5를 ROOT로 변환합니다.

| HDF5 | 설명 |
|------|------|
| track_selection 결과 | 3.1 출력 (실측) |
| pick_pgun2 hits | 3.5 출력 |
| pick_pgun2 effq | 3.5 출력 |

```bash
cd /home/icarus/NeutrinoLAB/tred/tred/2x2_ql/filter_mc_events

uv run filter_data.py /path/to/trackselected.hdf5 track_data.root
uv run filter_data.py /path/to/out_hits.hdf5 out_hits.root
uv run filter_data.py /path/to/out_effq.hdf5 out_effq.root
```

---

## 4. 실측 데이터 준비 워크플로우

### 4.1 트랙 선택

웹에서 받은 `packet-*.FLOW.hdf5`를 `preprocessing/track_selection.py`로 변환합니다. `--foutpath`에 FLOW 파일명의 시간을 넣어 출력을 구분합니다.

### 4.2 dQ/dx 확인

```bash
cd check_selection && uv run app.py
```

Dash + Plotly 앱으로 raw dQ/dx 확인 후 `event_list.txt`에 기록합니다.

### 4.3 트랙 병합 (merge.py)

```bash
uv run merge.py /path/to/prefix [hits | effq]
```

---

## 5. 분석 및 플롯

### 5.1 ROOT 플롯 (draw_totQ_totN.C)

3.6에서 만든 세 ROOT를 `scripts/draw_totQ_totN.C` 상단 경로에 넣어 실행합니다.

| 변수 | 대응 ROOT |
|------|-----------|
| `data_path` | track_selection (실측) |
| `mc_path` | pick_pgun2 hits |
| `effq_path` | pick_pgun2 effq |

```bash
cd /home/icarus/NeutrinoLAB/tred/tred/2x2_ql/filter_mc_events
root -l -b -q 'scripts/draw_totQ_totN.C'
```

### 5.2 HDF5 3D 시각화 (k3d_display/app.py)

`selected/hits`, `deselected/hits`, `picked/points` 구조의 HDF5를 3D로 시각화합니다.

```bash
cd /home/icarus/NeutrinoLAB/tred/tred/2x2_ql/filter_mc_events
cd k3d_display && uv run app.py
```

### 5.3 기타 플롯 스크립트

- `plots/draw_totQ_totN.C`, `plots/draw_AvgCurrVsDx.C`, `plots/compare_totQ.C`
- `scripts/make_plots.sh`

---

## 6. 주요 스크립트 참조

### 6.1 MuonLArSim

| 스크립트 | 용도 |
|---------|------|
| `prepare.py` | HDF5 picked points → Geant4 mac |
| `prepare_macs.sh` | run_list.txt 기반 배치 |
| `convert.py` | Geant4 CSV → HDF5 |
| `merge.py` | convert 출력 HDF5 → 단일 segments |

### 6.2 filter_mc_events

| 스크립트 | 용도 |
|---------|------|
| `many_muons.py` | TRED npz → HDF5 (hits/effq) |
| `filter_data.py` | HDF5 → ROOT |
| `pick_pgun2.py` | source + many_muons → 병합 |
| `merge.py` | 트랙 병합 (Data) |
| `k3d_display/app.py` | HDF5 3D 시각화 |

### 6.3 preprocessing

- `track_selection.py`: `.FLOW...` HDF5 → 트랙 선택 HDF5
- 상세: `preprocessing/track_selection_workflow.md`

### 6.4 배치 스크립트 (scripts/)

| 스크립트 | 용도 |
|---------|------|
| `run_tracks.sh` | npz → hdf5 변환 |
| `merge_pgun.sh` | pick_pgun 병합 |
| `run_filter.sh` | filter_hdf5 |
| `pgun_to_root.sh` | filter_data 배치 |

---

## 7. TRED 설정 (config.yaml)

- `response_path`: 검출기 응답
- `module_yaml`, `tile_yaml`: 지오메트리
- `threshold`: threshold_summary.hdf5
- `lifetime`, `uncorr_noise`, `reset_noise`, `thres_noise`
- `eff_q_out`: effq 출력 여부

예: `tred/tests/playground/for_2x2/config_for_pgun_mu_only.yaml`

---

## 8. 데이터 형식 요약

### HDF5

- `selected/hits/data`, `deselected/hits/data`
- `picked/points/data`, `picked/direction/data`, `picked/event_id/data`

### ROOT (track_data.root)

- `selected_data/hits`: totQ, totN, dx, tindex 등
- `selected_data/distances`: track 길이

---

*마지막 업데이트: 2025-02-11*
