#!/usr/bin/env python3
"""Plot all scalar InSAR fits named in an SDM .inp with GMT 6.

Default selection: pointwise or oblique fixed observation directions. Use -i
5,6,7,8 to specify dataset numbers explicitly (including axis-aligned SAR).
Each figure has obs, fit and res panels: obs = observation - correction,
fit = prediction, res = obs - fit. Displacement signs and units are kept.
Use the observation file stem for PDF and 600 dpi PNG names, GMT's native
polar palette, and decimal-degree map coordinates.
"""

from pathlib import Path

import numpy as np

from sdm_plot import (fit_arguments, read_fits, component, dataset_ids, unit_label,
                      fault_geometry, map_region, gmt, gmt_figure,
                      table_text, plot_fault)


def symmetric_range(values):
    peak = np.max(np.abs(values))
    peak = float(peak) if peak > 0 else 1.0
    return f"{-peak:.12g}/{peak:.12g}"


def plot_insar(fit, output, patches, traces, region, data_range, residual_range, unit):
    obs, prediction = fit[:, 2] - fit[:, 5], fit[:, 4]
    values = np.column_stack((fit[:, [1, 0]], obs, prediction, obs - prediction))
    with gmt_figure(output, patches, traces) as directory:
        for name, limits in (("data", data_range), ("residual", residual_range)):
            palette = gmt("makecpt", "-Cpolar", f"-T{limits}", "-D", "-H", cwd=directory)
            (directory / f"{name}.cpt").write_text(palette)
        gmt("subplot", "begin", "1x3", "-Fs8c/0", f"-R{region}", "-JM8c",
            "-M0.4c/0.2c", "-Cn0.6c", "-Cs1.5c", "-Baf", "-BWSne", "-D", cwd=directory)
        for i, title in enumerate(("obs", "fit", "res")):
            palette = "residual.cpt" if i == 2 else "data.cpt"
            gmt("subplot", "set", f"0,{i}", cwd=directory)
            gmt("basemap", f"-R{region}", "-JM8c", "-Baf", f"-BWSne+t{title}", cwd=directory)
            plot_fault(directory)
            gmt("plot", "-Sc0.06c", f"-C{palette}", data=table_text(values[:, [0, 1, i+2]]), cwd=directory)
            plot_fault(directory, trace=True)
            gmt("colorbar", f"-C{palette}", "-DJBC+w5c/0.2c+h+o0/0.7c", "-Baf",
                f"-Bx+l{title} ({unit})", cwd=directory)
        gmt("subplot", "end", cwd=directory)


def main():
    parser = fit_arguments(__doc__)
    parser.add_argument("-i", "--insar", metavar="IDS", help="Dataset numbers, e.g. 5,6,7,8")
    parser.add_argument("--data-range", help="Shared observation/fit min/max[/step], in input units")
    parser.add_argument("--residual-range", help="Residual min/max[/step], in input units")
    args = parser.parse_args()
    config, coordinates, fits = read_fits(args.input)
    ids = (dataset_ids(args.insar, len(fits)) if args.insar else
           [i for i, d in enumerate(config.datasets) if component(d.angles) is None])
    if not ids:
        parser.error("No scalar InSAR datasets selected or identified")
    names = [Path(config.datasets[i].filename).stem for i in ids]
    if len(set(names)) != len(names):
        parser.error("Selected InSAR datasets need distinct filename stems")
    patches, traces = fault_geometry(args.input.resolve().parent / config.slipout)
    output_dir = args.output_dir or args.input.resolve().parent
    for i, name in zip(ids, names, strict=True):
        fit = fits[i]
        obs, prediction = fit[:, 2] - fit[:, 5], fit[:, 4]
        data_range = args.data_range or symmetric_range(np.concatenate((obs, prediction)))
        residual_range = args.residual_range or symmetric_range(obs - prediction)
        region = map_region(coordinates[i], patches, args.region)
        output = output_dir / (name + ".pdf")
        print(f"InSAR dataset {i+1}: data range={data_range}, residual range={residual_range} {unit_label(config.datunit)}")
        plot_insar(fit, output, patches, traces, region, data_range, residual_range, unit_label(config.datunit))


if __name__ == "__main__":
    main()
