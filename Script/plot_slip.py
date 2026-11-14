#!/usr/bin/env python3
"""Save slip figures, a patch-corner table and separate segment traces.

SDM separates segments with blank lines in its combined slip output.
Longitude/latitude are in degrees; depth, local coordinates and patch
dimensions are in km; slip amplitude is in m.

Examples (run from the repository root):
    python Script/plot_slip.py case.inp
    python Script/plot_slip.py case.inp -o figures/slip --title "Maduo"
    python Script/plot_slip.py case.inp --cpt /path/to/slip_white_rainbow.cpt --vmax 7

The output prefix has no image extension: -o slip produces slip_3d.pdf,
slip_s01.pdf, slip_s02.pdf, etc., plus a 600 dpi PNG copy of every figure.
No title is added by default. All segment views share one inches/km scale.
Geometry is saved beside the figures as <prefix>_patches.dat (12 columns,
UL/UR/LR/LL longitude, latitude, positive-down depth) and <prefix>_trace.gmt
(two-column longitude/latitude projection of each segment's top patch edges).
Read slipout from .inp, relative to its directory. Plane arrows show hanging-wall
motion relative to footwall: (cos(rake), -sin(rake)) in strike/down-dip axes.
Only patches above 5% of the whole model's maximum slip have arrows.
Their length is the same across all segments; --vmax does not change this cutoff.
"""

import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from sdm_input import parse_input


REQUIRED = (
    "lat_deg", "lon_deg", "depth_km", "x_local_km", "y_local_km",
    "length_km", "width_km", "slp_am_m", "strike_deg", "dip_deg", "rake_deg",
)
RADIUS_KM = 6371.0088
PLANE_SIZE_IN = 8.0          # Longest side of the largest segment's drawing area.
COLORBAR_FRACTION = 0.65     # Relative to the drawing area's height.


def read_model(filename):
    """Read the header and the explicit, blank-line-separated SDM segments."""
    with filename.open() as stream:
        names = stream.readline().split()
        missing = [name for name in REQUIRED if name not in names]
        if missing:
            raise ValueError("missing columns: " + ", ".join(missing))
        blocks = [[]]
        for line in stream:
            if line.strip():
                blocks[-1].append(line)
            elif blocks[-1]:
                blocks.append([])

    segments = []
    for block in blocks:
        if not block:
            continue
        segment = np.atleast_1d(np.genfromtxt(block, names=names, dtype=float))
        if any(np.any(~np.isfinite(segment[name])) for name in REQUIRED):
            raise ValueError("the model contains NaN or infinite values")
        if np.any(segment["length_km"] <= 0) or np.any(segment["width_km"] <= 0):
            raise ValueError("patch lengths and widths must be positive")
        if np.any(segment["slp_am_m"] < 0):
            raise ValueError("slip amplitude must be nonnegative")
        segments.append(segment)
    if not segments:
        raise ValueError("the model has no patches")
    return segments


def local_xy(lon, lat):
    """Spherical local east/north in km, relative to min(lon), mean(lat)."""
    lon0, lat0 = float(np.min(lon)), float(np.mean(lat))
    east = RADIUS_KM * np.cos(np.deg2rad(lat0)) * np.deg2rad(lon - lon0)
    north = RADIUS_KM * np.deg2rad(lat - lat0)
    return east, north


def corners(east, north, depth, length, width, strike, dip):
    """Centre +/- L/2 along strike +/- W/2 down dip, with elevation = -depth.

    Strike is clockwise from north; down dip follows the right-hand rule.
    Each curved-fault patch is approximated by its local planar rectangle.
    Dip angles above 90 degrees remain supported.
    """
    strike, dip = np.deg2rad([strike, dip])
    along = np.array([np.sin(strike), np.cos(strike), 0.0])
    down_dip = np.array([
        np.cos(dip) * np.cos(strike),
        -np.cos(dip) * np.sin(strike),
        -np.sin(dip),
    ])
    centre = np.array([east, north, -depth])
    u, v = 0.5 * length * along, 0.5 * width * down_dip
    return np.array([centre - u - v, centre + u - v,
                     centre + u + v, centre - u + v])


def patch_vertices(model):
    """Return UL/UR/LR/LL east, north, elevation corners in model row order."""
    east, north = local_xy(model["lon_deg"], model["lat_deg"])
    return np.array([
        corners(e, n, row["depth_km"], row["length_km"], row["width_km"],
                row["strike_deg"], row["dip_deg"])
        for e, n, row in zip(east, north, model, strict=True)
    ])


def geographic_vertices(model, patches):
    """Invert local_xy: longitude/latitude in degrees, positive-down depth in km."""
    lon0, lat0 = float(np.min(model["lon_deg"])), float(np.mean(model["lat_deg"]))
    vertices = patches.copy()
    vertices[:, :, 0] = lon0 + np.rad2deg(
        patches[:, :, 0] / (RADIUS_KM * np.cos(np.deg2rad(lat0)))
    )
    vertices[:, :, 1] = lat0 + np.rad2deg(patches[:, :, 1] / RADIUS_KM)
    vertices[:, :, 2] = -patches[:, :, 2]
    return vertices


def write_geometry(filename, segments, vertices):
    """Write one 12-column row per patch and independent two-column top traces."""
    patch_file = filename.with_name(f"{filename.name}_patches.dat")
    trace_file = filename.with_name(f"{filename.name}_trace.gmt")
    columns = " ".join(
        f"lon_{corner}[deg] lat_{corner}[deg] depth_{corner}[km]"
        for corner in ("UL", "UR", "LR", "LL")
    )
    with patch_file.open("w") as table, trace_file.open("w") as trace:
        table.write(f"# {columns}; depth positive downward\n")
        offset = 0
        for number, segment in enumerate(segments, 1):
            segment_vertices = vertices[offset:offset + len(segment)]
            if number > 1:
                table.write("\n")
            np.savetxt(table, segment_vertices.reshape(-1, 12), fmt="%.10f")

            top = np.flatnonzero(segment["y_local_km"] == segment["y_local_km"].min())
            top = top[np.argsort(segment["x_local_km"][top], kind="stable")]
            trace.write(f"> segment={number}\n")
            np.savetxt(trace, segment_vertices[top, :2, :2].reshape(-1, 2),
                       fmt="%.10f")
            offset += len(segment)
    print(patch_file)
    print(trace_file)


def plot_3d(model, patches, vertices, norm, cmap, title, elev, azim):
    """Draw geographic corners with display proportions set by metric corners."""
    fig = plt.figure(figsize=(10, 5.5))
    ax = fig.add_subplot(projection="3d")
    poly = Poly3DCollection(
        vertices, array=model["slp_am_m"], norm=norm, cmap=cmap,
        edgecolors=(0, 0, 0, 0.18), linewidths=0.18,
    )
    ax.add_collection3d(poly)

    xyz = vertices.reshape(-1, 3)
    # Keep the display proportions in km, even though the horizontal axes use degrees.
    ranges = np.ptp(patches.reshape(-1, 3), axis=0)
    pad_km = 0.02 * max(ranges[:2])
    lat0 = float(np.mean(model["lat_deg"]))
    lon_pad = np.rad2deg(pad_km / (RADIUS_KM * np.cos(np.deg2rad(lat0))))
    lat_pad = np.rad2deg(pad_km / RADIUS_KM)
    ax.set_xlim(xyz[:, 0].min() - lon_pad, xyz[:, 0].max() + lon_pad)
    ax.set_ylim(xyz[:, 1].min() - lat_pad, xyz[:, 1].max() + lat_pad)
    ax.set_zticks(np.arange(0, 10 * np.ceil(xyz[:, 2].max() / 10) + 1, 10))
    ax.set_zlim(xyz[:, 2].max() + 1, -1)
    ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(5))
    ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    ax.set_xlabel("Longitude (°)", labelpad=10)
    ax.set_ylabel("Latitude (°)", labelpad=10)
    ax.set_zlabel("Depth (km)", labelpad=6)
    ax.set_title(title)
    ax.view_init(elev=elev, azim=azim)
    ax.set_box_aspect((max(ranges[0], 0.12 * ranges[1]),
                       max(ranges[1], 0.12 * ranges[0]), max(ranges[2], 2)))
    fig.colorbar(poly, ax=ax, location="right", orientation="vertical",
                 shrink=COLORBAR_FRACTION, pad=0.08, label="Slip (m)")
    return fig


def plane_vertices(segment):
    """Return rectangles in the segment's existing local coordinates."""
    return np.array([
        [(x - length / 2, y - width / 2), (x + length / 2, y - width / 2),
         (x + length / 2, y + width / 2), (x - length / 2, y + width / 2)]
        for x, y, length, width in zip(
            segment["x_local_km"], segment["y_local_km"],
            segment["length_km"], segment["width_km"], strict=True,
        )
    ])


def slip_directions(segment):
    """Unit hanging-wall displacement in strike/down-dip coordinates."""
    rake = np.deg2rad(segment["rake_deg"])
    return np.column_stack((np.cos(rake), -np.sin(rake)))


def plot_plane(segment, patches, norm, cmap, title, scale, arrow_length, arrow_cutoff):
    """Draw one segment using the inches/km scale shared by all segments."""
    xy = patches.reshape(-1, 2)
    xmin, ymin = xy.min(axis=0)
    xmax, ymax = xy.max(axis=0)
    length, width = xmax - xmin, ymax - ymin
    plot_width, plot_height = length * scale, width * scale
    # Margins, colorbar gap and width are in inches, independent of segment size.
    left, right, bottom, top = 0.45, 1.0, 0.35, 0.35
    bar_gap, bar_width = 0.2, 0.12
    bar_bottom = bottom + (1 - COLORBAR_FRACTION) / 2 * plot_height
    fig_width = plot_width + (left + right)
    fig_height = plot_height + (bottom + top)
    fig = plt.figure(figsize=(fig_width, fig_height))
    # Fixed physical margins keep text and colorbars from rescaling the patch grid.
    ax = fig.add_axes([left / fig_width, bottom / fig_height,
                       plot_width / fig_width, plot_height / fig_height])
    poly = PolyCollection(
        patches, array=segment["slp_am_m"], norm=norm, cmap=cmap,
        edgecolors=(0, 0, 0, 0.15), linewidths=0.15,
    )
    ax.add_collection(poly)
    active = segment["slp_am_m"] > arrow_cutoff
    direction = slip_directions(segment)[active] * arrow_length
    ax.quiver(segment["x_local_km"][active], segment["y_local_km"][active],
              direction[:, 0], direction[:, 1], angles="xy", scale_units="xy", scale=1,
              pivot="mid", units="inches", width=0.008, headwidth=3, headlength=4,
              color="black")
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Along strike (km)")
    ax.set_ylabel("Down dip (km)")
    ax.set_title(title)
    cax = fig.add_axes([(left + plot_width + bar_gap) / fig_width,
                        bar_bottom / fig_height, bar_width / fig_width,
                        COLORBAR_FRACTION * plot_height / fig_height])
    fig.colorbar(poly, cax=cax, orientation="vertical", label="Slip (m)")
    return fig


def save_figure(fig, filename):
    for suffix in (".pdf", ".png"):
        output = filename.with_suffix(suffix)
        fig.savefig(output, dpi=600, bbox_inches="tight", pad_inches=0.02)
        print(output)
    plt.close(fig)


def read_cpt(path):
    """Read RGB CPTs (z r/g/b z r/g/b); preserve nonuniform bins and jumps.

    The CPT domain is rescaled onto 0..vmax by the plot's Normalize, matching
    GMT makecpt -T0/vmax. This supports the supplied FFI RGB palette collection.
    """
    rows, special = [], {}
    for line in path.read_text().splitlines():
        if "COLOR_MODEL" in line and line.split("=", 1)[-1].strip() != "RGB":
            raise ValueError("--cpt requires an RGB palette")
        tokens = line.split("#", 1)[0].split()
        if not tokens:
            continue
        if tokens[0] in ("B", "F", "N"):
            special[tokens[0]] = np.array(tokens[1].split("/"), dtype=float) / 255
        elif len(tokens) == 4:
            rows.append((float(tokens[0]), np.array(tokens[1].split("/"), dtype=float)/255,
                         float(tokens[2]), np.array(tokens[3].split("/"), dtype=float)/255))
        else:
            raise ValueError(f"{path}: expected z r/g/b z r/g/b")
    if not rows:
        raise ValueError(f"{path}: empty palette")
    for i, (lo, c0, hi, c1) in enumerate(rows):
        if (not np.isfinite([lo, hi]).all() or lo >= hi
                or (i and not np.isclose(lo, rows[i-1][2], rtol=0, atol=1e-10))):
            raise ValueError("CPT intervals must increase and be contiguous")
        for color in (c0, c1):
            if color.shape != (3,) or not np.isfinite(color).all() or np.any((color < 0) | (color > 1)):
                raise ValueError("CPT RGB values must be between 0 and 255")
    start, end = rows[0][0], rows[-1][2]
    channels = {}
    for channel, name in enumerate(("red", "green", "blue")):
        points = [(0, rows[0][1][channel], rows[0][1][channel])]
        for previous, current in zip(rows, rows[1:]):
            points.append(((current[0]-start)/(end-start), previous[3][channel], current[1][channel]))
        points.append((1, rows[-1][3][channel], rows[-1][3][channel]))
        channels[name] = points
    cmap = mpl.colors.LinearSegmentedColormap(path.stem, channels, N=4096)
    for code, setter in (("B", cmap.set_under), ("F", cmap.set_over), ("N", cmap.set_bad)):
        if code in special:
            setter(special[code])
    return cmap


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("input", type=Path, help="SDM .inp; reads the slipout model it names")
    parser.add_argument("-o", "--output", type=Path,
                        help="output filename prefix without an image extension")
    parser.add_argument("--title", default="", help="optional title for each figure")
    parser.add_argument("--vmax", type=float,
                        help="colorbar maximum in metres (default: model maximum)")
    colors = parser.add_mutually_exclusive_group()
    colors.add_argument("--cmap", default="viridis", help="Matplotlib colormap (default: viridis)")
    colors.add_argument("--cpt", type=Path, help="RGB GMT CPT file, rescaled to 0..vmax")
    parser.add_argument("--elev", type=float, default=23, help="3-D elevation in degrees")
    parser.add_argument("--azim", type=float, default=-105, help="3-D azimuth in degrees")
    args = parser.parse_args()
    if args.output is not None and not args.output.name:
        parser.error("-o expects a nonempty filename prefix")
    if args.output is not None and args.output.suffix.lower() in (".pdf", ".png"):
        parser.error("-o expects a prefix without .pdf/.png; both formats are saved")

    config = parse_input(args.input)
    filename = args.input.resolve().parent / config.slipout
    segments = read_model(filename)
    model = np.concatenate(segments)
    vmax = args.vmax if args.vmax is not None else model["slp_am_m"].max()
    if not np.isfinite(vmax) or vmax <= 0:
        raise ValueError("--vmax must be finite and positive")
    norm = mpl.colors.Normalize(0, vmax, clip=True)
    cmap = read_cpt(args.cpt) if args.cpt else mpl.colormaps[args.cmap]
    output = args.output or filename.with_suffix("")
    output.parent.mkdir(parents=True, exist_ok=True)
    mpl.rcParams.update({"font.size": 9, "axes.linewidth": 0.8,
                         "xtick.direction": "out", "ytick.direction": "out"})

    patches = patch_vertices(model)
    vertices = geographic_vertices(model, patches)
    write_geometry(output, segments, vertices)
    fig = plot_3d(model, patches, vertices, norm, cmap, args.title, args.elev, args.azim)
    save_figure(fig, output.with_name(f"{output.name}_3d.pdf"))
    planes = [plane_vertices(segment) for segment in segments]
    scale = PLANE_SIZE_IN / max(np.ptp(plane.reshape(-1, 2), axis=0).max() for plane in planes)
    arrow_length = 0.65 * min(model["length_km"].min(), model["width_km"].min())
    arrow_cutoff = 0.05 * model["slp_am_m"].max()
    for number, (segment, plane) in enumerate(zip(segments, planes, strict=True), 1):
        fig = plot_plane(segment, plane, norm, cmap, args.title, scale, arrow_length, arrow_cutoff)
        save_figure(fig, output.with_name(f"{output.name}_s{number:02d}.pdf"))


if __name__ == "__main__":
    main()
