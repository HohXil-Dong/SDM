"""InSAR polynomial helper for make_sdm_corrections.py; no separate CLI.

Independent coefficients per track, in metres. Local x/y point east/north and
are divided by scale_km. No LOS projection, data weighting or datunit scaling.
This builds a design matrix without fitting/subtracting observations.
"""

import numpy as np

INSAR_MODES = ("ramp0", "ramp1", "ramp2", "ramp3")


def polynomial_matrix(coordinates, degree, scale_km):
    """Return the original local east/north polynomial block and its metadata."""
    if degree not in range(4) or not np.isfinite(scale_km) or scale_km <= 0:
        raise ValueError("Require degree 0..3 and finite positive scale_km")
    if (coordinates.ndim != 2 or coordinates.shape[1] != 2
            or len(coordinates) == 0 or not np.isfinite(coordinates).all()):
        raise ValueError("Expected nonempty finite latitude/longitude coordinates")
    latitude, longitude = coordinates.T
    if np.any(np.abs(latitude) > 90):
        raise ValueError("Latitude must be in [-90, 90]")
    if np.ptp(longitude) > 180:
        raise ValueError("Unwrap longitude before using a dateline-crossing dataset")
    lat0, lon0 = float(latitude.mean()), float(longitude.mean())
    x = (6371.0 * np.cos(np.deg2rad(lat0)) * np.deg2rad(longitude - lon0)
         / scale_km)
    y = 6371.0 * np.deg2rad(latitude - lat0) / scale_km
    powers = [(px, total - px) for total in range(degree + 1)
              for px in range(total, -1, -1)]
    matrix = np.column_stack([x**px * y**py for px, py in powers])
    if np.linalg.matrix_rank(matrix) < len(powers):
        raise ValueError("Polynomial columns are rank deficient; reduce degree")
    return matrix, {"latitude_origin_deg": lat0, "longitude_origin_deg": lon0,
                    "scale_km": scale_km, "powers_xy": powers}
