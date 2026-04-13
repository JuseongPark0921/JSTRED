"""
Generate muon particle gun macros from io_group geometry.
Muons are generated from the center of each io_group (or at a specified
distance from the anode) toward the anode at 0°, 30°, 60°, and 90°
(angle from anode plane).

Usage: python prepare_pgun_angled.py [energy] [odir] [n_runs] [distance_from_anode_cm]
  - distance_from_anode_cm: optional; if set, particle starts this many cm
    from the anode plane (inside detector). 0° = parallel to anode.

8 io_groups × 4 angles × 30 runs = 960 particles total per energy
"""

import numpy as np
import os
import sys

# 2x2 detector boundaries [x, y, z], each row [anode, cathode] (cm)
# io_group 1-8, index 0-7
BOUNDARIES = np.array([
    [[ 3.069, 33.34125], [-62.076, 62.076], [ 2.462, 64.538]],   # io_group 1
    [[63.931, 33.65875], [-62.076, 62.076], [ 2.462, 64.538]],   # io_group 2
    [[ 3.069, 33.34125], [-62.076, 62.076], [-64.538, -2.462]],  # io_group 3
    [[63.931, 33.65875], [-62.076, 62.076], [-64.538, -2.462]],  # io_group 4
    [[-63.931, -33.65875], [-62.076, 62.076], [ 2.462, 64.538]],  # io_group 5
    [[ -3.069, -33.34125], [-62.076, 62.076], [ 2.462, 64.538]],  # io_group 6
    [[-63.931, -33.65875], [-62.076, 62.076], [-64.538, -2.462]], # io_group 7
    [[ -3.069, -33.34125], [-62.076, 62.076], [-64.538, -2.462]], # io_group 8
])


def get_center_and_anode_direction(boundaries):
    """
    For each io_group, compute center position and unit direction toward anode.
    Anode is at boundaries[ig][0, 0] (first element of x row).
    """
    centers = []
    directions = []
    for b in boundaries:
        x_center = (b[0][0] + b[0][1]) / 2.0
        y_center = (b[1][0] + b[1][1]) / 2.0
        z_center = (b[2][0] + b[2][1]) / 2.0
        centers.append([x_center, y_center, z_center])

        anode_x = b[0][0]
        # Direction from center to anode (along x)
        sign = -1.0 if x_center > anode_x else 1.0
        directions.append([sign, 0.0, 0.0])
    return np.array(centers), np.array(directions)


def get_position_at_distance_from_anode(boundaries, distance_cm):
    """
    For each io_group, compute position at `distance_cm` from the anode plane,
    inside the detector (along normal into the bulk).
    """
    positions = []
    for b in boundaries:
        anode_x = b[0][0]
        cathode_x = b[0][1]
        y_center = (b[1][0] + b[1][1]) / 2.0
        z_center = (b[2][0] + b[2][1]) / 2.0
        # Into detector: +x if cathode > anode, else -x
        into_sign = 1.0 if cathode_x > anode_x else -1.0
        x_pos = anode_x + distance_cm * into_sign
        positions.append([x_pos, y_center, z_center])
    return np.array(positions)


def direction_at_angle(normal, angle_deg, tangent=None):
    """
    Get unit direction at `angle_deg` from the anode plane.
    - 90°: along normal (perpendicular to anode)
    - 60°: 60° from anode plane
    - 30°: 30° from anode plane
    - 0°: along the plane (grazing)

    normal: unit vector toward anode
    angle_deg: angle from anode plane (90 = straight, 60 = tilted)
    tangent: in-plane vector for tilt (if None, use y-axis projected)
    """
    normal = np.asarray(normal, dtype=float)
    normal = normal / np.linalg.norm(normal)

    # Choose tangent in y-z plane (orthogonal to normal which is along x)
    if tangent is None:
        if np.abs(normal[0]) > 0.99:
            tangent = np.array([0.0, 1.0, 0.0])
        else:
            tangent = np.array([0.0, 0.0, 1.0])
    tangent = np.asarray(tangent, dtype=float)
    tangent = tangent - np.dot(tangent, normal) * normal
    n = np.linalg.norm(tangent)
    if n > 1e-8:
        tangent = tangent / n
    else:
        tangent = np.array([0.0, 1.0, 0.0]) if np.abs(normal[1]) < 0.99 else np.array([0.0, 0.0, 1.0])
        tangent = tangent - np.dot(tangent, normal) * normal
        tangent = tangent / np.linalg.norm(tangent)

    # angle_deg from plane -> (90 - angle_deg) from normal
    # 90° from plane = 0° from normal: cos(0)=1, pure normal
    # 60° from plane = 30° from normal: cos(30)*normal + sin(30)*tangent
    theta_rad = np.radians(90 - angle_deg)
    direction = np.cos(theta_rad) * normal + np.sin(theta_rad) * tangent
    return direction / np.linalg.norm(direction)


if __name__ == "__main__":
    energy = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    odir = sys.argv[2] if len(sys.argv) > 2 else "."
    n_runs = int(sys.argv[3]) if len(sys.argv) > 3 else 30
    # Optional: distance (cm) from anode for track start position; None = use center
    distance_from_anode = float(sys.argv[4]) if len(sys.argv) > 4 else None

    estr = "{:.2f}".format(energy).replace(".", "p")
    os.makedirs(odir, exist_ok=True)

    centers, anode_normals = get_center_and_anode_direction(BOUNDARIES)
    if distance_from_anode is not None:
        positions = get_position_at_distance_from_anode(BOUNDARIES, distance_from_anode)
    else:
        positions = centers

    for angle_deg in [0, 30, 60, 90]:
        angle_label = "zdeg" if angle_deg == 0 else f"{angle_deg}deg"
        cmd = "/run/initialize\n"
        for io_group, (pos, normal) in enumerate(zip(positions, anode_normals), start=1):
            if angle_deg == 0:
                # 0° → along y-axis (0, 1, 0), parallel to anode plane
                direction = np.array([0.0, 1.0, 0.0])
                direction = direction / np.linalg.norm(direction)
            else:
                direction = direction_at_angle(normal, angle_deg)
            macro = f"""
# io_group {io_group}, {angle_label} toward anode
/gun/particle mu-
/gun/energy {energy} GeV
/gun/position {pos[0]} {pos[1]} {pos[2]} cm
/gun/direction {direction[0]} {direction[1]} {direction[2]}

/analysis/setFileName {odir}/run_ig{io_group}_{angle_label}_mu_{estr}GeV
/run/beamOn {n_runs}
"""
            cmd += macro
        outpath = os.path.join(odir, f"pgun_mu_{angle_label}_{estr}GeV.mac")
        with open(outpath, "w") as f:
            f.write(cmd)
        print(f"Wrote {outpath}")
