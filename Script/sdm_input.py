"""SDM2025 input records and observation tables shared by plotting/checkerboard tools."""

from dataclasses import dataclass
import os
from pathlib import Path
import shlex

import numpy as np


@dataclass
class Dataset:
    filename: str
    settings: str
    weight: float
    fixed_direction: bool
    angles: tuple | None


@dataclass
class Input:
    prefix: list
    observation_record: str
    datasets: list
    ns: int
    datunit: float
    nheader: int
    niter: int
    relaxation: str
    smoothing: str
    slipout: str
    gdout: list
    dependencies: list
    original_files: list


def check_sdm_filename(name):
    """SDM uses character*80 filenames, quoted in its input records."""
    if len(os.fsencode(name)) > 80 or any(c in name for c in "'\"\n\r"):
        raise ValueError(f"Invalid SDM filename: {name}")


def fields(line):
    lexer = shlex.shlex(line, posix=True)
    lexer.whitespace_split = True
    lexer.whitespace += ","
    lexer.commenters = "!"
    return list(lexer)


def real(token):
    return float(token.upper().replace("D", "E"))


def parse_input(path):
    """Read records in sdmgetinp.f order; keep scientific records unchanged."""
    # Keep legacy comment bytes until comments/correction bounds are discarded.
    records = [line for line in path.read_text(encoding="utf-8", errors="surrogateescape").splitlines()
               if line.strip() and not line.lstrip().startswith("#")]
    columns = [fields(line) for line in records]
    iearth, idisc, ns = int(columns[0][0]), int(columns[2][0]), int(columns[3][0])
    if iearth not in (0, 1, 2) or idisc not in (0, 1) or not 1 <= ns <= 99:
        raise ValueError("Invalid Earth/fault settings")

    dependencies, filenames = [], []
    if iearth in (1, 2):
        directory, *names = columns[1]
        suffixes = (".ss", ".ds", ".cl") if iearth == 1 else ("",)
        dependencies.extend(Path(directory) / (name + suffix)
                            for name in names for suffix in suffixes)
        filenames.extend(columns[1])

    position = 4
    for _ in range(ns):
        if idisc == 0:
            dependencies.append(Path(columns[position][4]))
            filenames.append(columns[position][4])
            position += 1
        else:
            position += 3 + int(columns[position + 2][0])
    prefix = records[:position]
    observation_record = records[position]
    tokens = columns[position]
    ngd, datunit, nheader = int(tokens[0]), real(tokens[1]), int(tokens[2])
    if ngd <= 0 or not np.isfinite(datunit) or datunit <= 0 or nheader < 0:
        raise ValueError("Invalid observation settings")
    position += 1
    datasets = []
    for _ in range(ngd):
        filename = columns[position][0]
        settings, tokens = records[position + 1], columns[position + 1]
        weight, direction = real(tokens[0]), int(tokens[1])
        if not np.isfinite(weight) or weight <= 0 or len(tokens) != (4 if direction == 1 else 2):
            raise ValueError("Invalid dataset weight/direction")
        angles = tuple(map(real, tokens[2:4])) if direction == 1 else None
        if angles is not None and (not np.isfinite(angles).all() or not 0 <= angles[0] <= 180):
            raise ValueError("Invalid incidence/azimuth")
        datasets.append(Dataset(filename, settings, weight, direction == 1, angles))
        position += 2
    tokens = columns[position]
    ndpar = int(tokens[0])
    if ndpar < 0:
        raise ValueError("ndpar must be nonnegative")
    original_files = [Path(tokens[1])] if ndpar else []
    position += 1 + ndpar  # Skip the correction record and its bounds.
    tokens = columns[position]
    niter, relaxation = int(tokens[0]), tokens[1]
    if niter < 0:
        raise ValueError("niter must be nonnegative")
    dependencies.append(Path(relaxation))
    smoothing = records[position + 1]
    slipout = columns[position + 2][0]
    output_names = [name for row in columns[position + 3:] for name in row]
    if len(output_names) != ngd + bool(ndpar):
        raise ValueError("Invalid correction/output records")
    filenames.extend([relaxation, slipout, *output_names, *(d.filename for d in datasets)])
    for name in filenames:
        check_sdm_filename(name)
    original_files.extend(Path(name) for name in output_names)
    return Input(
        prefix=prefix, observation_record=observation_record, datasets=datasets,
        ns=ns, datunit=datunit, nheader=nheader, niter=niter,
        relaxation=relaxation, smoothing=smoothing, slipout=slipout,
        gdout=output_names[:ngd], dependencies=dependencies,
        original_files=original_files,
    )


def render_input(template, niter, inputs, slipout, outputs):
    """Write the stage configuration with ndpar=0 and no blank lines."""
    records = template.prefix + [template.observation_record]
    for name in [slipout, *inputs, *outputs]:
        check_sdm_filename(name)
    for dataset, filename in zip(template.datasets, inputs, strict=True):
        records.extend((f"'{filename}'", dataset.settings))
    records.extend(("0", f"{niter} '{template.relaxation}'",
                    template.smoothing, f"'{slipout}'",
                    " ".join(f"'{name}'" for name in outputs)))
    return "\n".join(records) + "\n"


@dataclass
class Observations:
    lines: list
    indices: list
    values: np.ndarray


def read_observations(path, nheader, fixed_direction):
    with path.open(newline="") as stream:
        lines = stream.read().splitlines(keepends=True)
    ncolumns = 4 if fixed_direction else 6
    indices = list(range(nheader, len(lines)))
    rows = [fields(lines[i]) for i in indices]
    if not indices or any(len(row) != ncolumns for row in rows):
        raise ValueError(f"{path}: require header plus nonempty {ncolumns}-column rows")
    values = np.array([[real(token) for token in row] for row in rows])
    if not np.all(np.isfinite(values)) or np.any(values[:, 3] <= 0):
        raise ValueError(f"{path}: invalid observation/error")
    return Observations(lines, indices, values)
