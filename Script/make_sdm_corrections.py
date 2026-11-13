#!/usr/bin/env python3
"""Build SDM correction Green's functions from an inversion input (.inp).

Usage:
  python Script/make_sdm_corrections.py case.inp --list
  python Script/make_sdm_corrections.py case.inp -o correction.grn \\
      -g 1,2,3 offset-euler -g 4,5 euler -g 6,7 offset -i 8 ramp2

-g IDS MODE: one GPS group of 2/3 datasets; MODE = offset, euler, offset-euler.
-i ID MODE: one independent InSAR dataset; MODE = ramp0, ramp1, ramp2, ramp3.
Repeat -g/-i as needed. Dataset numbers start at 1 in .inp order; unselected
rows have zero correction. A dataset can appear in only one selection.

GPS directions come from fixed incidence/azimuth in .inp. Group columns follow
b_N, b_E, b_U, omega_X, omega_Y, omega_Z, retaining enabled nonzero columns.
NEU offset-euler has 6 columns; NE has 5. All GPS components share rotations.
InSAR polynomials use local east/north coordinates and independent coefficients.
Blocks follow their first dataset's .inp position, regardless of option order.
Observation rows always retain .inp and data-file order.

Data paths are relative to --workdir (default: .inp's directory), the directory
from which you run SDM. CLI input/output paths are relative to the shell cwd.
Output: one JSON header, then nobs rows by ndpar columns, unweighted metres per
parameter unit. No datunit/dparunit scaling or matrix-column normalization.
The input is not edited: set ndpar, matrix filename, parameter bounds and the
parameter-output filename in .inp according to the printed column definitions.
Requires NumPy; make_offset_euler.py and make_sdm_ramp.py are helper modules.
"""

import argparse
from dataclasses import dataclass
import json
import os
from pathlib import Path
import shlex

import numpy as np

from make_offset_euler import GPS_MODES, gps_matrix
from make_sdm_ramp import INSAR_MODES, polynomial_matrix


def real(token):
    return float(token.upper().replace("D", "E"))


@dataclass
class Dataset:
    number: int
    path: Path
    coordinates: np.ndarray
    fixed_angles: tuple | None
    rows: slice


def read_datasets(input_path, workdir):
    """Read through the observation section in sdmgetinp.f / sdmdata.f order."""
    # Only parse required records. Later parameter-bound comments in the original
    # examples contain legacy bytes; fault/Green's-function contents are not used.
    lines = iter(input_path.read_text(encoding="utf-8", errors="surrogateescape").splitlines())

    def record():
        for line in lines:
            if not line.strip() or line.startswith("#"):
                continue
            lexer = shlex.shlex(line, posix=True)
            lexer.whitespace_split = True
            lexer.whitespace += ","
            lexer.commenters = "!"
            return list(lexer)
        raise ValueError(f"Truncated SDM input: {input_path}")

    iearth = int(record()[0])
    record()  # Poisson ratio, layered-GF names or user-GF names.
    idisc, ns = int(record()[0]), int(record()[0])
    if iearth not in (0, 1, 2) or idisc not in (0, 1) or ns < 1:
        raise ValueError("Invalid Earth/fault settings")
    for _ in range(ns):
        record()
        if idisc == 1:
            record()
            nft = int(record()[0])
            if nft < 1:
                raise ValueError("Fault trace must have at least one point")
            for _ in range(nft):
                record()
    fields = record()
    ngd, datunit, nheader = int(fields[0]), real(fields[1]), int(fields[2])
    if ngd < 1 or not np.isfinite(datunit) or datunit <= 0 or nheader < 0:
        raise ValueError("Invalid ngd/datunit/nheader")
    datasets, row_start = [], 0
    for number in range(1, ngd + 1):
        path = (workdir / record()[0]).resolve()
        settings = record()
        weight, fixed = real(settings[0]), int(settings[1]) == 1
        if not np.isfinite(weight) or weight <= 0 or len(settings) != (4 if fixed else 2):
            raise ValueError(f"Dataset {number}: invalid weight/direction record")
        fixed_angles = tuple(map(real, settings[2:4])) if fixed else None
        ncols = 4 if fixed else 6
        data_lines = path.read_text(encoding="utf-8", errors="surrogateescape").splitlines()[nheader:]
        fields = [line.split("!", 1)[0].replace(",", " ").split() for line in data_lines]
        if not fields or any(len(row) != ncols for row in fields):
            raise ValueError(f"{path}: require {nheader} header lines then nonempty {ncols}-column rows")
        values = np.array([[real(x) for x in row] for row in fields])
        if not np.isfinite(values).all() or np.any(values[:, 3] <= 0):
            raise ValueError(f"{path}: nonfinite data or nonpositive uncertainty")
        if np.any(np.abs(values[:, 0]) > 90):
            raise ValueError(f"{path}: latitude outside [-90, 90]")
        angles = np.asarray([fixed_angles]) if fixed else values[:, 4:6]
        if not np.isfinite(angles).all() or np.any((angles[:, 0] < 0) | (angles[:, 0] > 180)):
            raise ValueError(f"{path}: invalid incidence/azimuth angles")
        datasets.append(Dataset(number, path, values[:, :2], fixed_angles,
                                slice(row_start, row_start + len(values))))
        row_start += len(values)
    return datasets, datunit, nheader


def correction_groups(gps, insar, count):
    """Validate explicit dataset selections and order their column blocks."""
    groups, used = [], set()
    for kind, specifications, modes in (("gps", gps, GPS_MODES), ("insar", insar, INSAR_MODES)):
        for selection, mode in specifications:
            if mode not in modes:
                raise ValueError(f"{kind} mode must be one of {modes}: {mode}")
            numbers = sorted(map(int, selection.split(",")))
            lengths = (2, 3) if kind == "gps" else (1,)
            if (len(numbers) not in lengths or len(set(numbers)) != len(numbers)
                    or any(n < 1 or n > count for n in numbers)):
                raise ValueError(f"{kind}: require {lengths} distinct dataset numbers in 1..{count}: {selection}")
            if used.intersection(numbers):
                raise ValueError(f"Dataset selected more than once: {selection}")
            used.update(numbers)
            groups.append((kind, numbers, mode))
    if not groups:
        raise ValueError("Select corrections with -g/-i; otherwise set ndpar=0 in SDM")
    return sorted(groups, key=lambda group: group[1][0])


def assemble_matrix(datasets, gps=(), insar=(), scale_km=100.0):
    """Assemble GPS shared columns and independent InSAR blocks in SDM row order."""
    if not np.isfinite(scale_km) or scale_km <= 0:
        raise ValueError("scale_km must be finite and positive")
    groups = correction_groups(gps, insar, len(datasets))
    dataset_metadata = [{"number": d.number, "file": str(d.path),
                         "rows_1based": [d.rows.start + 1, d.rows.stop],
                         "fixed_angles_deg": d.fixed_angles, "kind": None, "mode": None,
                         "columns_1based": [], "active_columns_1based": []} for d in datasets]
    blocks, columns, group_metadata = [], [], []
    for kind, numbers, mode in groups:
        members = [datasets[n - 1] for n in numbers]
        if kind == "gps":
            block, parameters, info = gps_matrix([d.coordinates for d in members],
                                                 [d.fixed_angles for d in members], mode)
        else:
            block, info = polynomial_matrix(members[0].coordinates, int(mode[-1]), scale_km)
            parameters = [(f"x^{px}*y^{py}", "m") for px, py in info["powers_xy"]]
        first_column = len(columns) + 1
        for name, unit in parameters:
            columns.append({"column": len(columns) + 1, "name": name, "unit": unit, "datasets": []})
        column_range = [first_column, len(columns)]
        group_metadata.append({"kind": kind, "datasets": numbers, "mode": mode,
                               "columns_1based": column_range, **info})
        start = 0
        for index, member in enumerate(members):
            stop = start + len(member.coordinates)
            part = block[start:stop]
            active_columns = (np.flatnonzero(np.any(part != 0, axis=0)) + first_column).tolist()
            for column in active_columns:
                columns[column - 1]["datasets"].append(member.number)
            dataset_metadata[member.number - 1].update({
                "kind": kind, "mode": mode, "columns_1based": column_range,
                "active_columns_1based": active_columns,
                "gps_component": info["components"][index] if kind == "gps" else None,
            })
            blocks.append((member.rows, slice(first_column - 1, len(columns)), part))
            start = stop
    matrix = np.zeros((datasets[-1].rows.stop, len(columns)))
    for rows, cols, block in blocks:
        matrix[rows, cols] = block
    return matrix, {"datasets": dataset_metadata, "groups": group_metadata, "columns": columns}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", type=Path, help="SDM2025 inversion input (.inp)")
    parser.add_argument("-o", "--output", type=Path, help="Output matrix; required unless --list")
    parser.add_argument("-g", "--gps", action="append", nargs=2, default=[], metavar=("IDS", "MODE"),
                        help="GPS group, e.g. -g 1,2,3 offset-euler; repeat for independent groups")
    parser.add_argument("-i", "--insar", action="append", nargs=2, default=[], metavar=("ID", "MODE"),
                        help="Independent InSAR correction, e.g. -i 8 ramp2; repeat for more datasets")
    parser.add_argument("--workdir", type=Path, help="SDM working directory (default: input directory)")
    parser.add_argument("--list", action="store_true", help="List dataset numbers/rows/directions and exit")
    parser.add_argument("--scale-km", type=float, default=100.0,
                        help="InSAR polynomial east/north coordinate scale [km] (default: 100)")
    args = parser.parse_args()
    if not args.list and (args.output is None or not (args.gps or args.insar)):
        parser.error("Specify -o and at least one -g/-i selection (or use --list)")
    workdir = (args.workdir or args.input.resolve().parent).resolve()
    datasets, datunit, nheader = read_datasets(args.input, workdir)
    print(f"SDM working directory: {workdir}")
    for dataset in datasets:
        direction = f"fixed inc/azi={dataset.fixed_angles}" if dataset.fixed_angles else "pointwise inc/azi in columns 5/6"
        print(f"Dataset {dataset.number}: rows {dataset.rows.start + 1}..{dataset.rows.stop}, "
              f"{direction}, {dataset.path}")
    if args.list:
        return
    matrix, metadata = assemble_matrix(datasets, args.gps, args.insar, args.scale_km)
    for path in [args.input, *(d.path for d in datasets)]:
        if args.output.resolve() == path.resolve() or (args.output.exists() and args.output.samefile(path)):
            parser.error(f"Output would overwrite an input: {path}")
    matrix_name = os.path.relpath(args.output.resolve(), workdir)
    if len(os.fsencode(matrix_name)) > 80 or any(c in matrix_name for c in "'\"\n\r"):
        parser.error("Output path relative to --workdir must fit SDM's 80-byte filename")
    metadata.update({"input": str(args.input.resolve()), "workdir": str(workdir),
                     "nobs": matrix.shape[0], "ndpar": matrix.shape[1],
                     "datunit": datunit, "nheader": nheader,
                     "matrix_units": "metres per parameter unit; unweighted"})
    np.savetxt(args.output, matrix, fmt="%.12e",
               header=json.dumps(metadata, ensure_ascii=True, separators=(",", ":")))
    print(f"Wrote {matrix.shape[0]} rows x {matrix.shape[1]} columns to {args.output}")
    print(f"SDM correction record: {matrix.shape[1]} '{matrix_name}'")
    print("Follow with one bounds line per column; append a correction-parameter output filename.")
    for group in metadata["groups"]:
        print(f"{group['kind']} {group['datasets']}: {group['mode']}, columns {group['columns_1based']}")
        if group.get("omitted_euler_axes"):
            print(f"  omitted zero-response axes: {group['omitted_euler_axes']}")
    for column in metadata["columns"]:
        print(f"  {column['column']}: datasets {column['datasets']}, {column['name']} [{column['unit']}]")


if __name__ == "__main__":
    main()
