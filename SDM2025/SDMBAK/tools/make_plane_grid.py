#!/usr/bin/env python3
"""Planar, row-wise coarsened SDM idisc=0 patches; use isref=5.

File units: lat/lon/strike/dip in degrees; depth/length/width in km;
pl/pw in metres. pl and pw are ALWAYS patch-centre coordinates.
Rows are ordered from shallow to deep, then along positive strike.
Geographic coordinates use SDM's spherical radius, 6371 km.
"""

import argparse
import math
from pathlib import Path

EARTH_RADIUS_KM = 6371.0
HEADER = "lat_deg lon_deg depth_km pl_m pw_m length_km width_km strike_deg dip_deg"


def geographic_position(lat, lon, north_km, east_km):
    """Spherical direct mapping from a local north/east tangent-plane chart."""
    distance = math.hypot(north_km, east_km)
    if distance == 0:
        return lat, lon
    azimuth = math.atan2(east_km, north_km)
    arc = distance / EARTH_RADIUS_KM
    phi = math.radians(lat)
    phi2 = math.asin(math.sin(phi) * math.cos(arc)
                     + math.cos(phi) * math.sin(arc) * math.cos(azimuth))
    delta_lon = math.atan2(math.sin(azimuth) * math.sin(arc) * math.cos(phi),
                           math.cos(arc) - math.sin(phi) * math.sin(phi2))
    return math.degrees(phi2), (lon + math.degrees(delta_lon) + 180) % 360 - 180


def make_grid(*, latitude, longitude, top_depth_km, strike, dip,
              length_km, width_km, layers, top_length_km,
              length_ratio=1.3, width_ratio=1.3):
    """Return nine-column centre-reference patches for ONE planar segment.

    Layer widths sum exactly to width_km. The target along-strike length
    grows geometrically, while L/n gives the actual length in each row.
    This is the SlipSolve row-coarsening rule with explicit SDM conventions.
    """
    values = (latitude, longitude, top_depth_km, strike, dip, length_km,
              width_km, top_length_km, length_ratio, width_ratio)
    if not all(math.isfinite(v) for v in values):
        raise ValueError("All geometric parameters must be finite")
    if not -90 < latitude < 90 or not -180 <= longitude <= 180:
        raise ValueError("Invalid geographic origin")
    if not 0 < dip < 180 or not 0 <= strike < 360:
        raise ValueError("Require 0 < dip < 180 and 0 <= strike < 360 degrees")
    if top_depth_km < 0 or min(length_km, width_km, top_length_km) <= 0:
        raise ValueError("Depth must be nonnegative and sizes positive")
    if layers < 1 or int(layers) != layers or min(length_ratio, width_ratio) < 1:
        raise ValueError("Require integer layers >= 1 and growth ratios >= 1")
    # Negative exponents avoid overflow for large layer counts/ratios.
    width_weights = [width_ratio ** (j - layers + 1) for j in range(layers)]
    total = math.fsum(width_weights)
    st, di = math.radians(strike), math.radians(dip)
    patches = []
    w_edge = 0.0
    for j, weight in enumerate(width_weights):
        dw = width_km * weight / total
        if j == layers - 1:
            dw = width_km - w_edge
        if dw <= 0:
            raise ValueError("Growth ratio/layer count produces unresolved widths")
        # MATLAB round for positive numbers, rather than Python ties-to-even.
        count = max(1, math.floor(length_km / top_length_km
                                 * length_ratio ** (-j) + 0.5))
        dl = length_km / count
        w = w_edge + dw / 2
        for i in range(count):
            s = (i + 0.5) * dl
            north = s * math.cos(st) - w * math.cos(di) * math.sin(st)
            east = s * math.sin(st) + w * math.cos(di) * math.cos(st)
            lat, lon = geographic_position(latitude, longitude, north, east)
            patches.append((lat, lon, top_depth_km + w * math.sin(di),
                            s * 1000, w * 1000, dl, dw, strike, dip))
        w_edge += dw
    return patches


def write_grid(path, patches):
    with Path(path).open("w", encoding="ascii") as stream:
        stream.write(HEADER + "\n")
        for row in patches:
            stream.write(" ".join(f"{v:.16g}" for v in row) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    for name in ("latitude", "longitude", "top-depth-km", "strike", "dip",
                 "length-km", "width-km", "top-length-km"):
        parser.add_argument("--" + name, type=float, required=True)
    parser.add_argument("--layers", type=int, required=True)
    parser.add_argument("--length-ratio", type=float, default=1.3)
    parser.add_argument("--width-ratio", type=float, default=1.3)
    args = vars(parser.parse_args())
    output = args.pop("output")
    patches = make_grid(**args)
    write_grid(output, patches)
    print(f"Wrote {len(patches)} patches to {output}; set idisc=0, isref=5")


if __name__ == "__main__":
    main()
