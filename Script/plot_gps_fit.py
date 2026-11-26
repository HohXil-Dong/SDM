#!/usr/bin/env python3
"""Plot GPS fits named in an SDM .inp using GMT 6.

By default, group positive N/E/U datasets with identical station coordinates
and row order. Ambiguous groups require -g 1,2 [-g 3,4,5]. Directions come
from incidence/azimuth, never from the filenames or order of -g numbers.
Obs = observation - correction; fit = prediction; residual = obs - fit.
Plots and the exported table retain the .inp displacement unit.
Save GPS1_hor/GPS1_ver, etc., as PDF and 600 dpi PNG. Group numbers follow
the selected groups' order in .inp; map coordinates use decimal degrees.
"""

import numpy as np

from sdm_plot import (fit_arguments, read_fits, component, dataset_ids, unit_label,
                      fault_geometry, map_region, gmt, gmt_figure,
                      table_text, plot_fault)


def gps_groups(config, coordinates, selections):
    components = [component(dataset.angles) for dataset in config.datasets]
    if selections:
        groups = [dataset_ids(selection, len(components)) for selection in selections]
    else:
        groups = []
        for index, label in enumerate(components):
            if label is None:
                continue
            matches = [group for group in groups
                       if np.array_equal(coordinates[index], coordinates[group[0]])]
            if matches:
                matches[0].append(index)
            else:
                groups.append([index])
    used = set()
    for group in groups:
        labels = [components[i] for i in group]
        if used.intersection(group):
            raise ValueError("A dataset may appear in only one GPS group")
        used.update(group)
        if None in labels or len(set(labels)) != len(labels):
            raise ValueError(f"Ambiguous/non-NEU GPS group {[i+1 for i in group]}; specify distinct components with -g")
        if ("N" in labels) != ("E" in labels):
            raise ValueError(f"GPS group {[i+1 for i in group]} needs both N and E, or U alone")
        if any(not np.array_equal(coordinates[i], coordinates[group[0]]) for i in group):
            raise ValueError("GPS group station coordinates/order differ; do not silently reorder stations")
        if len(np.unique(coordinates[group[0]], axis=0)) != len(coordinates[group[0]]):
            raise ValueError("GPS station coordinates contain duplicate rows")
    return sorted(groups, key=lambda group: group[0]), components


def gps_table(ids, components, fits):
    """lon lat E/N/U corrected observations, predictions, residuals; missing U -> NaN."""
    values = np.full((len(fits[ids[0]]), 11), np.nan)
    values[:, :2] = fits[ids[0]][:, [1, 0]]
    for i in ids:
        axis = "ENU".index(components[i])
        obs, fit = fits[i][:, 2] - fits[i][:, 5], fits[i][:, 4]
        values[:, 2+axis], values[:, 5+axis], values[:, 8+axis] = obs, fit, obs-fit
    return values


def vectors(table, vertical, fitted, scale):
    column = 5 if fitted else 2
    if vertical:
        amplitude = table[:, column+2]
        active = amplitude != 0
        return table_text(np.column_stack((table[active, :2],
                          np.where(amplitude[active] > 0, 90, 270), np.abs(amplitude[active])*scale)))
    return table_text(np.column_stack((table[:, :2], table[:, column:column+2],
                                       np.zeros((len(table), 3)))))


def plot_gps(table, vertical, output, patches, traces, region, scale, reference, unit):
    with gmt_figure(output, patches, traces) as directory:
        gmt("set", "PROJ_LENGTH_UNIT", "cm", cwd=directory)
        gmt("basemap", f"-R{region}", "-JM14c", "-Baf", "-BWSne", cwd=directory)
        plot_fault(directory)
        gmt("plot", "-Sc0.06c", "-Gwhite", "-W0.4p,gray50", data=table_text(table[:, :2]), cwd=directory)
        for fitted, color, pen, head in ((False, "gray20", "1.2p", "0.24c"),
                                         (True, "#D55E00", "0.8p", "0.18c")):
            data = vectors(table, vertical, fitted, scale)
            if data:
                args = (["plot", f"-Sv{head}+e+n{head}/0"] if vertical else
                        ["velo", f"-Se{scale}c/0+f0", f"-A{head}+e"])
                gmt(*args, f"-W{pen},{color}", f"-G{color}", data=data, cwd=directory)
        plot_fault(directory, trace=True)
        west, east, south, north = map(float, region.split("/"))
        x, y = west+0.08*(east-west), south+0.08*(north-south)
        if vertical:
            gmt("plot", "-Sv0.22c+e", "-W1p,gray20", "-Ggray20",
                data=f"{x} {y} 90 {reference*scale}\n", cwd=directory)
        else:
            gmt("velo", f"-Se{scale}c/0+f0", "-A0.22c+e", "-W1p,gray20", "-Ggray20",
                data=f"{x} {y} {reference} 0 0 0 0\n", cwd=directory)
        gmt("text", "-F+f8p,Helvetica,gray20+jBL", "-D0.15c/0.24c",
            data=f"{x} {y} {reference:g} {unit}\n", cwd=directory)
        legend = ("S 0.3c - 0.5c - 1.2p,gray20 0.7c obs\n"
                  "S 0.3c - 0.5c - 0.8p,#D55E00 0.7c fit\n")
        if vertical:
            legend += "L 8p Helvetica L Up = uplift; down = subsidence\n"
        gmt("legend", "-DjTR+w" + ("5c" if vertical else "2.8c") + "+o0.2c", "-F+gwhite",
            data=legend, cwd=directory)


def main():
    parser = fit_arguments(__doc__)
    parser.add_argument("-g", "--gps", action="append", default=[], metavar="IDS",
                        help="Explicit GPS group, e.g. -g 1,2,3; repeat for separate groups")
    parser.add_argument("--scale", type=float, help="Arrow length [cm per input displacement unit]")
    parser.add_argument("--reference", type=float, help="Reference arrow in input displacement units")
    args = parser.parse_args()
    config, coordinates, fits = read_fits(args.input)
    groups, components = gps_groups(config, coordinates, args.gps)
    if not groups:
        parser.error("No GPS datasets selected or identified")
    patches, traces = fault_geometry(args.input.resolve().parent / config.slipout)
    output_dir = args.output_dir or args.input.resolve().parent
    for number, ids in enumerate(groups, 1):
        table = gps_table(ids, components, fits)
        labels = {components[i] for i in ids}
        peak = 0.0
        for column in (2, 5):
            if "N" in labels:
                peak = max(peak, np.max(np.hypot(table[:, column], table[:, column+1])))
            if "U" in labels:
                peak = max(peak, np.max(np.abs(table[:, column+2])))
        scale = args.scale if args.scale is not None else (1.5/peak if peak > 0 else 1.0)
        reference = args.reference if args.reference is not None else 1.0/scale
        if not np.isfinite([scale, reference]).all() or min(scale, reference) <= 0:
            parser.error("--scale and --reference must be finite and positive")
        region = map_region(coordinates[ids[0]], patches, args.region)
        name = f"GPS{number}"
        output_dir.mkdir(parents=True, exist_ok=True)
        np.savetxt(output_dir / (name + "_gps.dat"), table, fmt="%.12g",
                   header="lon lat E_obs N_obs U_obs E_fit N_fit U_fit E_res N_res U_res")
        print(f"{name} datasets {[i+1 for i in ids]}: {[components[i] for i in ids]}; "
              f"scale={scale:g} cm/unit, reference={reference:g} {unit_label(config.datunit)}")
        for vertical, label in ((False, "hor"), (True, "ver")):
            if ("U" if vertical else "N") in labels:
                plot_gps(table, vertical, output_dir / f"{name}_{label}.pdf",
                         patches, traces, region, scale, reference, unit_label(config.datunit))


if __name__ == "__main__":
    main()
