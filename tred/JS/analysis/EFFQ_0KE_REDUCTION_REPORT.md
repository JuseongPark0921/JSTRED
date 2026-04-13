# 0ke 부근 effq 수가 줄어드는 경우의 수 – 전체 파이프라인 분석

이 문서는 `Geant4 → TRED → many_muons → tredsim_to_root → analyze_events` 파이프라인에서 **0ke 부근 effq 개수가 줄어들 수 있는 모든 지점**을 정리한 보고서입니다.

---

## 1. 파이프라인 개요

```
Geant4 (MuonLArSim) → HDF5 segments
    → TRED simulation → npz (hits, effq)
    → many_muons.py → HDF5 (hits, effq)
    → tredsim_to_root.py → ROOT (selected_data/hits)
    → analyze_events.py → plots
```

**핵심 사실**
- **hits**: threshold를 넘은 픽셀만 있음 (nd_readout)
- **effq**: 모든 픽셀의 true ionization charge (ChunkSum, threshold 없음)
- 따라서 원래 effq에는 hits보다 **더 많은 저에너지(0ke 근처) 픽셀**이 포함됨

---

## 2. 0ke 부근 effq를 줄이는 경우의 수

### 2.1 TRED simulation (graph_effq.py)

| 항목 | 설명 | 0ke 영향 |
|------|------|----------|
| **effq에 threshold 없음** | effq는 ChunkSum만 수행, Q cut 없음 | - |
| **current_mask (hits만)** | `currents.location`이 `inds_range` 밖이면 hits에서 제거. **effq에는 해당 없음** | - |
| **hits vs effq 픽셀 겹침** | effq 픽셀 ⊆ charge 그리드, hits 픽셀 = threshold 통과 픽셀만 | effq 쪽에 저-Q 픽셀이 더 많음 |

**결론**: TRED 자체는 0ke effq를 줄이지 않음. effq는 threshold 영향을 받지 않음.

---

### 2.2 many_muons.py

| 항목 | 설명 | 0ke 영향 |
|------|------|----------|
| **Q cut** | 없음. 모든 charge 그대로 HDF5로 출력 | - |
| **np.unique(chid)** | `(io_group, flatten_index, event_id)` 기준 unique. `inv`만 계산하고, **실제로 데이터를 줄이지는 않음** | - |
| **mismatch_tpc** | `sys.argv[4]`로 io_group +2 변환. 선택적 | - |

**결론**: many_muons 단계에서 0ke effq 감소 요인 없음.

---

### 2.3 tredsim_to_root.py

| # | 항목 | 코드 위치 | 설명 | 0ke 영향 |
|---|------|-----------|------|----------|
| 1 | **io_group 범위** | L162: `for itpc in [0,1,2,3,4,5,6,7]` | io_group 0–7만 처리. 1–8 코딩을 쓰는 데이터면 8이 누락될 수 있음 | 일부 이벤트 누락 가능 |
| 2 | **prep_per_event_mc Exception** | L166–168: `except Exception: continue` | `yz_line`, `xline` 등 fitting 실패 시 해당 event/io_group 전체 스킵 | 일부 effq 손실 |
| 3 | **len(xyz) < 2** | L172–173: `if len(xyz) < 2: continue` | 1개 픽셀만 있는 event/io_group은 전체 드롭 | **0ke 단일 픽셀 이벤트 대부분 제거** |
| 4 | **DBSCAN clustering** | L74: `eps=0.0001` | (io_group, y, z)에서 0.0001 cm 이내 클러스터링. 1 픽셀 = 1 cluster 유지 | 거의 영향 없음 (eps 매우 작음) |
| 5 | **sel_uni_pxl_mc** | L71: `thres_const=0.0` | MC용 고정 threshold 0. Q cut 없음 | - |

**요약**: tredsim_to_root에서 0ke effq 감소의 주된 원인은 **단일 픽셀 event/io_group 제거**(`len(xyz)<2`)와 **fitting 예외 처리**이다.

---

### 2.4 analyze_events.py

| # | 항목 | 코드 위치 | 설명 | 0ke 영향 |
|---|------|-----------|------|----------|
| 1 | **_merge_hits_effq** | L219–236 | **hits에 존재하는 픽셀만** effq와 매칭. hits에 없는 effq 픽셀은 모두 제외 | **가장 큰 요인.** threshold 미달로 hits에 없는 저-Q effq 픽셀 대량 제거 |
| 2 | **_filter_tindex0** | L132–151, L226–227 | `tindex==0`만 사용 (픽셀당 1 entry) | 카운트 중복 제거, 0ke 비율에는 거의 영향 없음 |
| 3 | **effq_qmin** | L194–195, `--effq-qmin` | `plot_effq_raw` 등에서 `totQ > effq_qmin` cut | `effq_qmin > 0`이면 0ke 영역 자체 제거 |
| 4 | **_pixel_key rounding** | L166: `ndec=4` | `(event_id, io_group, y, z)`에서 y,z를 소수 4자리로 반올림 | 좌표 미세 차이로 일부 매칭 실패 가능 |

**요약**: analyze_events에서 0ke effq 감소의 주된 원인은 **_merge_hits_effq에 의한 “hits 존재 픽셀만 사용”**이다. 저-Q effq 픽셀은 hits에 없을 가능성이 커서 대부분 빠진다.

---

### 2.5 draw_totQ_totN.C (참조)

| 항목 | 설명 | 0ke 영향 |
|------|------|----------|
| `tindex == 0` | 픽셀당 첫 번째 hit만 사용 | 동일 |
| `totQ > 5` (또는 3, 7) | effq histogram용 cut | 0–5 keV effq는 histogram에서 완전히 제거 |

---

## 3. 요약표: 0ke effq 감소 요인

| 순위 | 단계 | 항목 | 영향도 | 비고 |
|------|------|------|--------|------|
| 1 | **analyze_events** | _merge_hits_effq (hits 매칭) | **매우 큼** | hits에 없는 effq 픽셀 전부 제거. 저-Q가 주로 해당 |
| 2 | **tredsim_to_root** | len(xyz) < 2 drop | 중간 | 단일 픽셀 event/io_group 제거 |
| 3 | **tredsim_to_root** | prep_per_event_mc Exception | 작음 | fitting 실패 시 event/io_group 제거 |
| 4 | **analyze_events** | effq_qmin > 0 | 사용 시 큼 | 0ke 영역을 아예 제거 |
| 5 | **analyze_events** | _pixel_key rounding | 작음 | y,z 반올림으로 인한 매칭 손실 |
| 6 | **draw_totQ_totN.C** | totQ > 5 cut | histogram만 | 해당 플롯에서 0–5 keV 제거 |

---

## 4. 10ke threshold에서 0ke 형태가 다른 이유

1. **10ke sim**: hits는 10 keV 근처 threshold로 생성되므로, 저-Q effq 픽셀은 대부분 hits에 없음.
2. **_merge_hits_effq**: hits에 있는 픽셀만 effq와 매칭 → 저-Q effq가 대량으로 제거됨.
3. **draw_totQ_totN.C**: effq를 **standalone**으로 그림. `totQ>5` cut만 있어, merge는 하지 않음.
4. **analyze_events**: merge 결과만 사용 → 0ke 부근 effq가 C 스크립트보다 훨씬 적게 남음.

**해결 방향**

- **plot_effq_raw**: merge 없이 effq만 사용 → 0ke 형태는 draw_totQ_totN.C에 더 가까워짐.
- **Group A/B 플롯**: merge를 쓰므로, 0ke 근처는 “hits가 있는 픽셀의 effq”에 한정됨.

---

## 5. 참고: pick_pgun2 / filter_data 경로 (angled_tests와 다름)

| 스크립트 | effq 0ke 관련 |
|----------|----------------|
| **pick_pgun2** | effq는 `qthres=0`, dqdx 등에서 Q cut 없음. `--no_sel` 시 dropout 없음 |
| **filter_data** | `itpc in [1,2,3,4,7,8]` → io_group 5, 6 제외. `threshold_summary.hdf5`로 threshold 사용 (data용) |

angled_tests 경로에서는 **tredsim_to_root**를 사용하며, pick_pgun2 / filter_data는 사용하지 않음.
