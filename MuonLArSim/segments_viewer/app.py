"""
Segments HDF5 viewer - direct visualization of convert_angled / convert_pgun output.
Expects HDF5 with 'segments' dataset (event_id, x, y, z, x_start, y_start, z_start, x_end, y_end, z_end, ...).

Usage: cd segments_viewer && uv run app.py
"""

import os
import numpy as np
import h5py
from threading import Lock
from flask import Flask, request, render_template_string, abort, jsonify

import k3d

# 2x2 detector boundaries (cm)
BOUNDARIES = [
    [[3.069, 33.34125], [-62.076, 62.076], [2.462, 64.538]],
    [[63.931, 33.65875], [-62.076, 62.076], [2.462, 64.538]],
    [[3.069, 33.34125], [-62.076, 62.076], [-64.538, -2.462]],
    [[63.931, 33.65875], [-62.076, 62.076], [-64.538, -2.462]],
    [[-63.931, -33.65875], [-62.076, 62.076], [2.462, 64.538]],
    [[-3.069, -33.34125], [-62.076, 62.076], [2.462, 64.538]],
    [[-63.931, -33.65875], [-62.076, 62.076], [-64.538, -2.462]],
    [[-3.069, -33.34125], [-62.076, 62.076], [-64.538, -2.462]],
]


def load_segments(path: str) -> list[dict]:
    """Load segments HDF5 and build records per event_id."""
    with h5py.File(path, "r") as f:
        if "segments" not in f:
            raise RuntimeError(f"No 'segments' dataset in {path}")
        segments = f["segments"][:]

    eids = np.unique(segments["event_id"])
    records = []
    for eid in eids:
        m = segments["event_id"] == eid
        s = segments[m]
        # Segment midpoints
        points = np.column_stack([s["x"], s["y"], s["z"]]).astype(np.float32)
        # Segment lines (start -> end)
        starts = np.column_stack([s["x_start"], s["y_start"], s["z_start"]]).astype(np.float32)
        ends = np.column_stack([s["x_end"], s["y_end"], s["z_end"]]).astype(np.float32)
        line_vertices = np.vstack([starts, ends])
        line_indices = np.column_stack([
            np.arange(len(starts)),
            np.arange(len(starts)) + len(starts),
        ]).astype(np.uint32)
        records.append({
            "event_id": int(eid),
            "points": points,
            "line_vertices": line_vertices,
            "line_indices": line_indices,
            "n_segments": len(s),
        })
    return records


def add_bounding_boxes(plot, all_bounds, color=0x888888, width=0.5):
    cube_edges = np.array([
        [0, 1], [1, 2], [2, 3], [3, 0],
        [4, 5], [5, 6], [6, 7], [7, 4],
        [0, 4], [1, 5], [2, 6], [3, 7],
    ], dtype=np.uint32)
    vertices_list = []
    indices_list = []
    offset = 0
    for bounds in all_bounds:
        (xmin, xmax), (ymin, ymax), (zmin, zmax) = bounds
        corners = np.array([
            [xmin, ymin, zmin], [xmax, ymin, zmin], [xmax, ymax, zmin], [xmin, ymax, zmin],
            [xmin, ymin, zmax], [xmax, ymin, zmax], [xmax, ymax, zmax], [xmin, ymax, zmax],
        ], dtype=np.float32)
        vertices_list.append(corners)
        indices_list.append(cube_edges + offset)
        offset += 8
    vertices = np.vstack(vertices_list).astype(np.float32)
    indices = np.vstack(indices_list).astype(np.uint32)
    box = k3d.lines(vertices=vertices, indices=indices, color=color, indices_type="segment", width=width)
    box.pickable = False
    plot += box


def plot_record(rec: dict):
    plot = k3d.plot(grid_visible=False, grid_auto_fit=True, camera_auto_fit=True, height=700)
    add_bounding_boxes(plot, BOUNDARIES)
    if rec["points"].size > 0:
        plot += k3d.points(rec["points"], color=0xff0000, point_size=0.4, name="segments")
    if rec["line_indices"].size > 0:
        plot += k3d.lines(
            rec["line_vertices"],
            indices=rec["line_indices"],
            color=0x0066ff,
            indices_type="segment",
            shader="simple",
            width=0.3,
            name="track",
        )
    return plot


app = Flask(__name__)
RECORDS = []
CURRENT_PATH = None
_load_lock = Lock()


def _load(path: str) -> int:
    global RECORDS, CURRENT_PATH
    if not path or not os.path.exists(path):
        raise RuntimeError(f"File not found: {path}")
    records = load_segments(path)
    with _load_lock:
        RECORDS = records
        CURRENT_PATH = path
    return len(records)


INDEX_HTML = """
<!doctype html>
<html>
<head>
  <meta charset="utf-8"/>
  <title>Segments Viewer</title>
  <style>
    body { font-family: system-ui, sans-serif; margin: 16px; }
    .row { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; }
    select, button, input { padding: 6px 10px; font-size: 14px; }
    #viewer { width: 100%; height: 720px; border: 0; }
    .muted { color: #666; }
    .ok { color: #16a34a; } .warn { color: #ef4444; } .hidden { display: none; }
  </style>
</head>
<body>
  <h2>Segments HDF5 Viewer</h2>
  <div class="row" style="margin-bottom: 12px">
    <input id="path" type="text" placeholder="Path to segments .h5" size="70" value="{{ current_path or '' }}"/>
    <button id="load">Load</button>
    {% if records|length %}
      <span class="ok">Loaded {{ records|length }} events</span>
    {% else %}
      <span class="warn">No file loaded.</span>
    {% endif %}
  </div>
  <div id="controls" class="{{ '' if records|length else 'hidden' }}">
    <div class="row">
      <label for="record">Event:</label>
      <select id="record">
        {% for i, r in enumerate(records) %}
          <option value="{{ i }}">E:{{ r['event_id'] }} ({{ r['n_segments'] }} seg)</option>
        {% endfor %}
      </select>
      <button id="prev">← Prev</button>
      <button id="next">Next →</button>
    </div>
    <iframe id="viewer" src="/view/0"></iframe>
  </div>
  <div id="empty" class="{{ 'hidden' if records|length else '' }}">
    <p class="muted">Load a segments HDF5 file to begin.</p>
  </div>
  <script>
    document.getElementById('load').onclick = async () => {
      const path = document.getElementById('path').value.trim();
      if (!path) { alert('Enter path'); return; }
      const res = await fetch('/load', {
        method: 'POST',
        headers: {'Content-Type': 'application/json'},
        body: JSON.stringify({ path })
      });
      if (res.ok) location.reload();
      else alert('Load failed: ' + await res.text());
    };
    const dd = document.getElementById('record');
    const viewer = document.getElementById('viewer');
    function goTo(idx) {
      if (idx < 0 || idx >= dd.options.length) return;
      dd.value = String(idx);
      viewer.src = '/view/' + idx;
    }
    if (dd) {
      document.getElementById('prev').onclick = () => goTo(parseInt(dd.value) - 1);
      document.getElementById('next').onclick = () => goTo(parseInt(dd.value) + 1);
      dd.onchange = () => goTo(parseInt(dd.value));
    }
  </script>
</body>
</html>
"""


@app.route("/")
def index():
    return render_template_string(
        INDEX_HTML,
        records=RECORDS,
        current_path=CURRENT_PATH,
        enumerate=enumerate,
    )


@app.route("/load", methods=["POST"])
def load_route():
    data = request.get_json(silent=True) or {}
    path = data.get("path", "").strip()
    try:
        n = _load(path)
        return jsonify({"ok": True, "count": n})
    except Exception as e:
        return (str(e), 400)


@app.route("/view/<int:index>")
def view(index: int):
    if not RECORDS:
        abort(400, "No data loaded.")
    if index < 0 or index >= len(RECORDS):
        abort(404)
    return plot_record(RECORDS[index]).get_snapshot()


if __name__ == "__main__":
    app.run(debug=True, port=5001)
