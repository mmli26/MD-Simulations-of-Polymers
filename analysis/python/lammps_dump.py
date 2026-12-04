"""Shared reader for LAMMPS custom dump files (``dump.<step>.txt``).

The simulations in this repo wrote two layouts over time:

    ITEM: ATOMS id type x y z xu yu zu        (8 columns)
    ITEM: ATOMS id mol type x y z xu yu zu    (9 columns)

Column positions are taken from the ``ITEM: ATOMS`` header, so either works.
"""
import os
import re

import numpy as np

_DUMP_NAME = re.compile(r"dump\.(\d+)\.txt$")


def timestep_from_path(path):
    """Return the timestep encoded in a ``dump.<step>.txt`` file name."""
    match = _DUMP_NAME.search(os.path.basename(path))
    if match is None:
        raise ValueError(f"Not a dump.<step>.txt file: {path}")
    return int(match.group(1))


def read_unwrapped_coords(path):
    """Read one dump file and return an (n_atoms, 3) array of unwrapped
    coordinates (xu, yu, zu), sorted by atom id.

    Returns ``None`` if the file cannot be read or parsed.
    """
    try:
        with open(path, "r") as f:
            n_atoms = None
            for line in f:
                if line.startswith("ITEM: NUMBER OF ATOMS"):
                    n_atoms = int(next(f))
                elif line.startswith("ITEM: ATOMS"):
                    columns = line.split()[2:]
                    break
            else:
                print(f"Warning: no 'ITEM: ATOMS' section in {path}")
                return None
            if n_atoms is None:
                print(f"Warning: no 'ITEM: NUMBER OF ATOMS' in {path}")
                return None

            try:
                id_col = columns.index("id")
                xyz_cols = [columns.index(c) for c in ("xu", "yu", "zu")]
            except ValueError:
                print(f"Warning: {path} needs id, xu, yu, zu columns; found {columns}")
                return None

            data = np.loadtxt(f, max_rows=n_atoms, ndmin=2)
    except (IOError, StopIteration, ValueError) as e:
        print(f"Warning: failed to read {path}: {e}")
        return None

    data = data[data[:, id_col].argsort()]
    return data[:, xyz_cols]


def split_into_chains(coords, nn):
    """Group id-sorted coordinates into consecutive chains of ``nn`` monomers.

    Returns an array of shape (n_chains, nn, 3).
    """
    n_chains = len(coords) // nn
    return coords[: n_chains * nn].reshape(n_chains, nn, 3)
