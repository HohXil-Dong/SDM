"""GPS helper for make_sdm_corrections.py; no separate command-line interface.

Sphere radius: 6371000 m; rotation is omega cross r. Offsets are local NEU
translations [m], rotation parameters are radians. GPS component directions
come from the fixed incidence/azimuth in .inp, not filenames or dataset order.
"""

import numpy as np

EARTH_RADIUS_M = 6_371_000.0
GPS_MODES = ("offset", "euler", "offset-euler")
PARAMETERS = (("b_N", "m"), ("b_E", "m"), ("b_U", "m"),
              ("omega_X", "rad"), ("omega_Y", "rad"), ("omega_Z", "rad"))
EULER_ZERO_TOLERANCE = 8 * np.finfo(float).eps * EARTH_RADIUS_M


def offset_euler_matrix(stations):
    """Build the (3N, 6) matrix from an (N, 2) latitude/longitude array."""
    if stations.ndim != 2 or stations.shape[1] != 2 or len(stations) == 0:
        raise ValueError("Expected a nonempty latitude/longitude table with two columns")
    if not np.all(np.isfinite(stations)):
        raise ValueError("Station coordinates must be finite")
    if np.any(np.abs(stations[:, 0]) > 90):
        raise ValueError("Latitude must be between -90 and 90 degrees")

    lat, lon = np.deg2rad(stations).T
    n = len(stations)
    matrix = np.zeros((3 * n, 6))
    north = matrix[:n]
    east = matrix[n:2 * n]
    up = matrix[2 * n:]

    north[:, 0] = 1.0
    east[:, 1] = 1.0
    up[:, 2] = 1.0

    # Project omega cross r onto each station's north/east/up directions.
    north[:, 3] = EARTH_RADIUS_M * np.sin(lon)
    north[:, 4] = -EARTH_RADIUS_M * np.cos(lon)
    east[:, 3] = -EARTH_RADIUS_M * np.sin(lat) * np.cos(lon)
    east[:, 4] = -EARTH_RADIUS_M * np.sin(lat) * np.sin(lon)
    east[:, 5] = EARTH_RADIUS_M * np.cos(lat)
    # Rotation is tangential to a sphere: the three up-response columns stay zero.
    return matrix


def gps_component(angles):
    """Identify positive N/E/U from fixed incidence/azimuth, in degrees."""
    if angles is None:
        raise ValueError("GPS requires fixed incidence/azimuth in .inp")
    incidence, azimuth = np.deg2rad(angles)
    direction = np.array([np.sin(incidence)*np.cos(azimuth),
                          np.sin(incidence)*np.sin(azimuth), np.cos(incidence)])
    for name, axis in zip("NEU", np.eye(3)):
        if np.allclose(direction, axis, rtol=0, atol=1e-12):
            return name
    raise ValueError(f"GPS direction must be positive N/E/U, got {angles}")


def gps_matrix(coordinates, angles, mode):
    """Stack a GPS group's component rows into one shared, canonical NEU/XYZ basis."""
    if mode not in GPS_MODES:
        raise ValueError(f"GPS mode must be one of {GPS_MODES}")
    if len(coordinates) not in (2, 3) or len(angles) != len(coordinates):
        raise ValueError("A GPS group must contain two or three component datasets")
    components = [gps_component(pair) for pair in angles]
    if len(set(components)) != len(components):
        raise ValueError(f"Duplicate GPS component directions: {components}")
    blocks = []
    for points, component in zip(coordinates, components):
        count, axis = len(points), "NEU".index(component)
        blocks.append(offset_euler_matrix(points)[axis*count:(axis+1)*count])
    full = np.vstack(blocks)
    if mode == "offset":
        full[:, 3:] = 0
    elif mode == "euler":
        full[:, :3] = 0
    active = np.any(full != 0, axis=0)
    active[3:] = np.max(np.abs(full[:, 3:]), axis=0) > EULER_ZERO_TOLERANCE
    if mode != "offset" and not active[3:].any():
        raise ValueError("The GPS group has no Euler response")
    matrix = full[:, active]
    # Scaling is only for rank detection; matrix entries retain physical units.
    norms = np.linalg.norm(matrix, axis=0)
    if np.linalg.matrix_rank(matrix / norms) < matrix.shape[1]:
        raise ValueError("GPS correction columns are dependent for these stations")
    parameters = [p for p, keep in zip(PARAMETERS, active) if keep]
    return matrix, parameters, {
        "components": components, "earth_radius_m": EARTH_RADIUS_M,
        "euler_zero_tolerance_m_per_rad": EULER_ZERO_TOLERANCE,
        "omitted_euler_axes": [p[0] for p, keep in zip(PARAMETERS[3:], active[3:])
                               if mode != "offset" and not keep],
    }
