#!/usr/bin/env python3
"""Check SDM2025 .inp records and referenced files; complete mismatched outputs.

Usage: python Script/check_sdm_input.py case.inp [--check-only]
Paths in .inp are relative to its directory. Only output records are rewritten,
and only after the other checks pass. Defaults: slip_model.dat, each observation
basename + .txt (including its original suffix), and para.dat when ndpar > 0.
Correct output counts keep the existing names. --check-only never writes.
Checks are structural; no inversion, matrix-rank test or grid redesign is done.
"""

import argparse
from pathlib import Path

import numpy as np

from sdm_input import fields, real, check_sdm_filename, read_observations


def require(condition, message):
    if not condition:
        raise ValueError(message)


def numbers(tokens):
    values = np.array([real(token) for token in tokens])
    require(np.isfinite(values).all(), "Numeric values must be finite")
    return values


def read_matrix(path, columns):
    """Patch/correction files: one header, then exactly one numeric row per line."""
    rows = [fields(line) for line in path.read_text().splitlines()[1:]]
    require(bool(rows) and all(len(row) == columns for row in rows),
            f"{path}: require one header followed by {columns}-column rows")
    return np.array([numbers(row) for row in rows])


def check_rake(tokens):
    lower, upper, maximum = numbers(tokens)
    require(-180 <= lower <= upper <= 360 and maximum > 0,
            "Fault: require -180 <= rake1 <= rake2 <= 360 and maxslip > 0")


def check_input(path):
    """Return original text, output record indices, and replacement names or None."""
    lines = path.read_bytes().decode("utf-8", errors="surrogateescape").splitlines(keepends=True)
    records = [(i, line) for i, line in enumerate(lines)
               if line.strip() and not line.lstrip().startswith("#")]
    position = 0
    protected = {path.resolve()}

    def take(label, count=None):
        nonlocal position
        require(position < len(records), f"Missing {label} record")
        i, line = records[position]
        position += 1
        tokens = fields(line)
        require(count is None or len(tokens) == count,
                f"Line {i+1}, {label}: expected {count} fields, got {len(tokens)}")
        return tokens

    def file(name, prefix="", suffix=""):
        require(bool(name), "Filename must not be empty")
        check_sdm_filename(name)
        target = path.parent / (prefix + name + suffix)
        require(target.is_file(), f"Missing file: {target}")
        protected.add(target.resolve())
        return target

    # Earth model: only existence is checked for external Green's functions.
    iearth = int(take("EARTHMODEL", 1)[0])
    require(iearth in (0, 1, 2), "EARTHMODEL: iearth must be 0, 1 or 2")
    if iearth == 0:
        poisson, = numbers(take("Poisson ratio", 1))
        require(0 <= poisson < 0.5, "EARTHMODEL: require 0 <= poisson < 0.5")
    else:
        directory, *names = take("Green's function paths", 4 if iearth == 1 else 3)
        require(bool(directory), "Green's function directory must not be empty")
        check_sdm_filename(directory)
        for component, name in enumerate(names):
            for suffix in ((".ss", ".ds", ".cl") if iearth == 1 else ("",)):
                if iearth == 1 and component == 2 and suffix == ".cl":
                    continue  # sdmdgrn.f skips the tangential CL response.
                if iearth == 1:  # sdmdgrn.f combines the two character*80 fields.
                    file(name, directory.rstrip("/") + "/", suffix)
                else:
                    file(directory.rstrip("/") + "/" + name)
    print("EARTHMODEL: OK")

    idisc = int(take("idisc", 1)[0])
    ns = int(take("segment count", 1)[0])
    require(idisc in (0, 1) and ns > 0, "Fault: require idisc=0/1 and ns > 0")
    for _ in range(ns):
        tokens = take("fault segment", 6 if idisc == 0 else 5)
        int(tokens[0])  # Segment label; processing order is the input order.
        if idisc == 0:
            check_rake(tokens[1:4])
            int(tokens[5])  # isref: 1..4 are corners; all other integers mean centre.
            patches = read_matrix(file(tokens[4]), 9)
            require(np.all(np.abs(patches[:, 0]) <= 90) and np.all(patches[:, 2] >= 0)
                    and np.all(patches[:, 5:7] > 0)
                    and np.all((patches[:, 8] > 0) & (patches[:, 8] < 180)),
                    "Patch file: invalid latitude, depth, length/width or dip")
        else:
            depth, width, strike, spacing = numbers(tokens[1:])
            # mstrike outside [0,360] requests trace-based estimation in SDM.
            require(depth >= 0 and width > 0 and spacing > 0,
                    "Fault: require topdep >= 0, width > 0 and patchsize > 0")
            check_rake(take("rake bounds and maxslip", 3))
            nft = int(take("trace point count", 1)[0])
            require(nft >= 2, "Fault: require at least two trace points")
            for _ in range(nft):
                lat, lon, topdip, botdip = numbers(take("trace point", 4))
                require(abs(lat) <= 90 and 0 < topdip < 180 and 0 < botdip < 180,
                        "Trace point: require latitude in [-90,90] and dips in (0,180)")
    print(f"Fault geometry: OK ({ns} segments)")

    tokens = take("observation settings", 3)
    ngd, datunit, nheader = int(tokens[0]), real(tokens[1]), int(tokens[2])
    require(ngd > 0 and np.isfinite(datunit) and datunit > 0 and nheader >= 0,
            "Observations: require ngd > 0, datunit > 0 and nheader >= 0")
    datasets, nobs = [], 0
    for _ in range(ngd):
        name = take("observation filename", 1)[0]
        target = file(name)
        tokens = take("observation weight/direction")
        require(len(tokens) in (2, 4), "Observations: expected 2 or 4 direction fields")
        weight, flag = real(tokens[0]), int(tokens[1])
        fixed = flag == 1  # Like SDM, any other integer selects pointwise directions.
        require(np.isfinite(weight) and weight > 0 and len(tokens) == (4 if fixed else 2),
                "Observations: invalid weight or direction fields")
        obs = read_observations(target, nheader, fixed).values
        incidence = numbers(tokens[2:4])[:1] if fixed else obs[:, 4]
        require(np.all(np.abs(obs[:, 0]) <= 90)
                and np.all((incidence >= 0) & (incidence <= 180)),
                f"{name}: latitude outside [-90,90] or incidence outside [0,180]")
        datasets.append(name)
        nobs += len(obs)
    print(f"Observations: OK ({ngd} datasets, {nobs} rows)")

    tokens = take("correction settings")
    require(bool(tokens), "Missing correction settings")
    ndpar = int(tokens[0])
    require(ndpar >= 0 and len(tokens) == (2 if ndpar else 1),
            "Corrections: require ndpar >= 0, with a matrix filename only when ndpar > 0")
    if ndpar:
        target = file(tokens[1])
        for _ in range(ndpar):
            lower, upper = numbers(take("correction bounds", 2))
            require(lower <= upper, "Corrections: lower bound exceeds upper bound")
        matrix = read_matrix(target, ndpar)
        require(len(matrix) == nobs, f"{target}: expected {nobs} rows, got {len(matrix)}")
    print(f"Corrections: OK ({ndpar} parameters)")

    tokens = take("iteration settings", 2)
    niter = int(tokens[0])
    require(niter >= 0, "Iterations: require niter >= 0")
    check_sdm_filename(tokens[1])
    if niter > 0:
        file(tokens[1])
    tokens = take("smoothing settings", 3)
    require(int(tokens[0]) in (1, 2) and int(tokens[2]) in (0, 1),
            "Smoothing: require ismooth=1/2 and izhy=0/1")
    numbers(tokens[1:2])  # SDM accepts negative weights and resets them to zero.
    print("Iteration settings: OK")

    output_records = records[position:]
    try:
        output_fields = [fields(line) for _, line in output_records]
    except ValueError:  # An unclosed quote in the output section is also repaired.
        output_fields = []
    matched = (len(output_fields) >= 2 and len(output_fields[0]) == 1
               and sum(map(len, output_fields[1:])) == ngd + bool(ndpar))
    defaults = ["slip_model.dat", *(Path(name).name + ".txt" for name in datasets)]
    if ndpar:
        defaults.append("para.dat")
    outputs = [name for row in output_fields for name in row] if matched else defaults
    for name in outputs:
        require(bool(name), "Output filename must not be empty")
        check_sdm_filename(name)
    paths = [(path.parent / name).resolve() for name in outputs]
    require(len(set(paths)) == len(paths), "Output names collide; use distinct dataset basenames")
    require(not protected.intersection(paths), "An output would overwrite an input/data file")
    if niter == 0:
        file(outputs[0])  # Forward mode reads the slip model before rewriting it.
    return lines, [i for i, _ in output_records], None if matched else outputs


def complete_outputs(lines, indices, names):
    """Replace only active output records, preserving comments and other sections."""
    newline = "\r\n" if any(line.endswith("\r\n") for line in lines) else "\n"
    records = [f"'{names[0]}'{newline}", " ".join(f"'{s}'" for s in names[1:]) + newline]
    if not indices:
        text = "".join(lines)
        return text + (newline if text and not text.endswith("\n") else "") + "".join(records)
    replacements = {indices[0]: records[0]}
    if len(indices) > 1:
        replacements[indices[1]] = records[1]
    else:
        replacements[indices[0]] += records[1]
    return "".join(replacements.get(i, "" if i in indices else line)
                   for i, line in enumerate(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", type=Path, help="SDM .inp to check and complete in place")
    parser.add_argument("--check-only", action="store_true", help="Report without modifying the input")
    args = parser.parse_args()
    try:
        lines, indices, names = check_input(args.input.resolve())
        if names is None:
            print("Outputs: OK; input unchanged")
        else:
            print("Outputs missing/extra or malformed; defaults:\n  " + "\n  ".join(names))
            if args.check_only:
                raise SystemExit(1)
            text = complete_outputs(lines, indices, names)
            args.input.write_bytes(text.encode("utf-8", errors="surrogateescape"))
            print(f"Updated only output records: {args.input}")
    except (OSError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
