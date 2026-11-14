"""Shared input preparation and GMT calls for the two SDM fit plots."""

import argparse
from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

from sdm_input import parse_input, read_observations


def fit_arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("input", type=Path, help="SDM .inp; paths are relative to its directory")
    parser.add_argument("-o", "--output-dir", type=Path, help="Figure directory (default: input directory)")
    parser.add_argument("--region", help="GMT west/east/south/north (default: data and fault extent)")
    return parser


def read_fits(input_path):
    """Return configuration, original station arrays and six-column fit tables."""
    config = parse_input(input_path)
    directory = input_path.resolve().parent
    coordinates, fits = [], []
    for dataset, name in zip(config.datasets, config.gdout, strict=True):
        obs = read_observations(directory / dataset.filename, config.nheader, dataset.fixed_direction)
        fit = np.loadtxt(directory / name, skiprows=1, ndmin=2)
        if (fit.shape != (len(obs.values), 6) or not np.isfinite(fit).all()
                or not np.allclose(fit[:, :2], obs.values[:, :2], rtol=0, atol=5.1e-6)):
            raise ValueError(f"{name}: invalid fit table or station order differs from observations")
        coordinates.append(obs.values[:, :2])
        fits.append(fit)
    return config, coordinates, fits


def component(angles):
    """Positive NEU axes are GPS candidates; oblique/pointwise directions are scalar."""
    if angles is None:
        return None
    inc, azi = np.deg2rad(angles)
    direction = [np.sin(inc) * np.cos(azi), np.sin(inc) * np.sin(azi), np.cos(inc)]
    for label, axis in zip("NEU", np.eye(3)):
        if np.allclose(direction, axis, rtol=0, atol=1e-12):
            return label
    return None


def dataset_ids(selection, count):
    ids = [int(token) - 1 for token in selection.split(",")]
    if not ids or len(set(ids)) != len(ids) or any(i < 0 or i >= count for i in ids):
        raise ValueError(f"Expected distinct dataset numbers in 1..{count}: {selection}")
    return sorted(ids)


def unit_label(datunit):
    return {1.0: "m", 0.01: "cm", 0.001: "mm"}.get(datunit, f"input unit = {datunit:g} m")


def fault_geometry(model_path):
    """Compute overlays directly from slipout; no prerequisite plot/sidecar files."""
    from plot_slip import read_model, patch_vertices, geographic_vertices
    segments = read_model(model_path)
    model = np.concatenate(segments)
    vertices = geographic_vertices(model, patch_vertices(model))
    traces, offset = [], 0
    for segment in segments:
        top = np.flatnonzero(segment["y_local_km"] == segment["y_local_km"].min())
        top = top[np.argsort(segment["x_local_km"][top], kind="stable")]
        traces.append(vertices[offset + top, :2, :2].reshape(-1, 2))
        offset += len(segment)
    return vertices[:, :, :2], traces


def map_region(coordinates, patches, requested):
    if requested:
        bounds = np.array([float(x) for x in requested.split("/")])
        if (bounds.shape != (4,) or not np.isfinite(bounds).all()
                or bounds[0] >= bounds[1] or bounds[2] >= bounds[3]):
            raise ValueError("--region must be west/east/south/north with increasing bounds")
    else:
        points = np.vstack([coordinates[:, ::-1], patches.reshape(-1, 2)])
        low, high = points.min(axis=0), points.max(axis=0)
        pad = np.maximum((high - low) * 0.08, 0.02)
        bounds = np.array([low[0]-pad[0], high[0]+pad[0], low[1]-pad[1], high[1]+pad[1]])
    if bounds[2] <= -90 or bounds[3] >= 90:
        raise ValueError("Mercator region must exclude the poles")
    return "/".join(f"{value:.8g}" for value in bounds)


def gmt(*args, cwd, data=None):
    return subprocess.run(["gmt", *map(str, args)], input=data, text=True, cwd=cwd,
                          env={**os.environ, "GMT_SESSION_NAME": str(os.getpid()),
                               "GMT_USERDIR": str(cwd)},
                          check=True, stdout=subprocess.PIPE).stdout


@contextmanager
def gmt_figure(output, patches, traces):
    """Isolate GMT history, CPTs and temporary data; publish only finished figures."""
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="sdm-plot-") as name:
        directory = Path(name)
        for filename, blocks in (("patches.xy", patches), ("trace.xy", traces)):
            with (directory / filename).open("w") as stream:
                for block in blocks:
                    stream.write(">\n")
                    np.savetxt(stream, block, fmt="%.10f")
        gmt("begin", "figure", "pdf,png", "E600", cwd=directory)
        gmt("set", "MAP_FRAME_TYPE", "plain", "FONT_ANNOT_PRIMARY", "9p",
            "FONT_LABEL", "10p", "FONT_TITLE", "11p", "FORMAT_GEO_MAP", "ddd.xF", cwd=directory)
        yield directory
        gmt("end", cwd=directory)
        for suffix in (".pdf", ".png"):
            filename = output.with_suffix(suffix)
            shutil.copyfile(directory / ("figure" + suffix), filename)
            print(filename)


def table_text(values):
    return "".join(" ".join(f"{x:.12g}" for x in row) + "\n" for row in values)


def plot_fault(directory, trace=False):
    gmt("plot", "trace.xy" if trace else "patches.xy",
        "-W1p,black" if trace else "-W0.25p,gray60", *([] if trace else ["-L"]), cwd=directory)
