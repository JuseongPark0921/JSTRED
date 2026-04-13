### Track Selection Workflow

> `track_selection.py`에서 트랙을 선택하는 전체 워크플로우

---

#### 1. Pre-processing

```
┌─────────────────────────────────────────────────────────────┐
│  HDF5 파일 로드                                               │
│  └─ charge/calib_prompt_hits/data                            │
│  └─ charge/events/data + ref                                 │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  필터: n_ext_trigs ≥ 1                                       │
│  (외부 트리거가 1개 이상인 이벤트만 처리)                         │
└─────────────────────────────────────────────────────────────┘
```

---

#### 2. Event Loop

```
for each event_id in uni_event_ids:
    │
    ├─► load_event(hits, event_id)
    │
    └─► for each io_group in event:
              │
              ├─► load_io_group(event_hits, io_group)
              │
              └─► [조건] n_hits < 20 → SKIP (다음 io_group)
                              │
                              ▼
                        [Step 3: Clustering]
```

---

#### 3. DBSCAN Clustering

```
┌─────────────────────────────────────────────────────────────┐
│  cluster_hits(io_group_hits)                                 │
│                                                             │
│  • Input: (x, y, z) hit coordinates                          │
│  • eps = 3 cm        → 이웃으로 인정할 최대 거리                 │
│  • min_samples = 5   → 클러스터 최소 밀도                       │
│  • min_samples_total = 30 → 유지할 최소 클러스터 크기             │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Output: cluster_hits_in_event[]                             │
│  └─ 각 클러스터: hit 배열 + cluster_id                         │
│  └─ 크기 < 30 인 클러스터 → label=-1 로 제거                     │
└─────────────────────────────────────────────────────────────┘
```

---

#### 4. Track Fitting (각 클러스터별)

```
for each cluster in clustered_hits:
    │
    └─► track_fitting(cluster_hits)
              │
              ├─────────────────────────────────────────────────┐
              │  Iteration 1: 직선성 검사                         │
              │  ─────────────────────────────────────────────  │
              │  • PCA(n_components=2) on centered points       │
              │  • explained_variance_ratio[0] ≥ 1-pca_tolerance│
              │  • NO → track_ok=False, RETURN                   │
              └─────────────────────────────────────────────────┘
              │
              ├─────────────────────────────────────────────────┐
              │  Iteration 2: 양끝 outlier 제거                   │
              │  ─────────────────────────────────────────────  │
              │  • projection onto 1st principal direction       │
              │  • 양끝 cut_fraction(15%) each side 제거          │
              │  • PCA on trimmed points                         │
              │  • NO → track_ok=False, RETURN                   │
              └─────────────────────────────────────────────────┘
              │
              └─────────────────────────────────────────────────┐
                 Iteration 3: 거리 기반 hit selection              │
                 ─────────────────────────────────────────────  │
                 • distance = |points × direction|                │
                 • distance < dmax 인 hit만 유지                   │
                 • 최종 PCA(n=1) → track direction                 │
                 • endpoints = projection min/max on line         │
                 └─────────────────────────────────────────────────┘
                              │
                              ▼
                    (track_ok, direction, centroid,
                     selected_hits, dropped_hits,
                     pminpmax, endpoints)
```

---

#### 5. Selection Cuts (track_ok=True 인 경우만)

```
┌─────────────────────────────────────────────────────────────┐
│  Cut 1: Endpoints on different faces                         │
│  ─────────────────────────────────────────────────────────  │
│  face_ids, dmin = closest_face(endpts, io_group)              │
│  • face_ids[0] ≠ face_ids[1]  → 박스 관통                     │
│  • dmin ≤ dmax_cut (2 cm)     → face에 충분히 근접             │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Cut 2: Minimum track length                                │
│  ─────────────────────────────────────────────────────────  │
│  ||endpts[1] - endpts[0]|| ≥ l_track_max (30 cm)              │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Cut 3: Angle to anode (x-axis)                              │
│  ─────────────────────────────────────────────────────────  │
│  |direction_x| / ||direction|| ≤ sinThetaMax (0.05)           │
│  → anode에 거의 직각인 트랙만                                   │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Cut 4: Distance to anode                                    │
│  ─────────────────────────────────────────────────────────  │
│  dtoa ∈ [dtoa_min, dtoa_max]  (default: [0, 100] cm)         │
└─────────────────────────────────────────────────────────────┘
```

---

#### 6. Final Track Selection (IO group 내)

```
┌─────────────────────────────────────────────────────────────┐
│  여러 클러스터가 Cut 통과한 경우                                │
│                                                             │
│  isel = argmax( len(track_hits[i].fitted_hits) )              │
│                                                             │
│  → Fitted hit 수가 가장 많은 트랙 선택                           │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  선택된 트랙:                                                 │
│  • selected  → fitted hits (track에 속하는 hit)                 │
│  • deselected → 다른 클러스터 전체 + 선택된 트랙의 dropped hits  │
└─────────────────────────────────────────────────────────────┘
```

---

#### 7. Output

```
HDF5 파일 구조:
├── selected/hits/data      → 선택된 트랙의 hit
├── deselected/hits/data    → 선택되지 않은 hit (모두)
├── picked/
│   ├── direction/data      → 트랙 방향 벡터
│   ├── centroid/data       → 트랙 중심
│   ├── event_id/data
│   ├── points/data         → (pmin, pmax) 6D
│   ├── io_group/data
│   ├── end_points/data     → 트랙 양끝점
│   └── distance_to_anode/data
└── source_file
```

---

#### Parameter Summary

| Parameter | Default | Description |
|-----------|---------|-------------|
| `eps` | 3 cm | DBSCAN neighborhood radius |
| `min_samples` | 5 | DBSCAN min density |
| `min_samples_total` | 30 | Min cluster size to keep |
| `pca_tolerance` | 0.05 | Max 1 - explained_variance_ratio |
| `cut_fraction` | 0.15 | Fraction to trim from each end |
| `dmax` | 2 cm | Max distance from hit to fitted line |
| `dmax_cut` | 2 cm | Max distance from endpoint to face |
| `l_track_max` | 30 cm | Min track length |
| `sinThetaMax` | 0.05 | Max |cos(θ)| to anode (x-axis) |
