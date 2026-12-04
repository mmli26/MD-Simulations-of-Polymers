"""Bond-bond orientational correlation <b_i . b_{i+s}> versus bond separation s."""
import argparse
import os
from collections import defaultdict

import numpy as np

from lammps_dump import read_unwrapped_coords, split_into_chains


def calculate_bibk(snapshots):
    """Average <b_i . b_{i+s}> over every chain in every snapshot.

    ``snapshots`` is a list of arrays shaped (n_chains, nn, 3).
    """
    dot_sums = defaultdict(float)
    counts = defaultdict(int)

    print(f"Analyzing {len(snapshots)} snapshots for BIBK...")
    for chains in snapshots:
        bonds = chains[:, 1:] - chains[:, :-1]                      # (n_chains, nn-1, 3)
        norms = np.linalg.norm(bonds, axis=2, keepdims=True)
        unit = np.divide(bonds, norms, out=np.zeros_like(bonds), where=norms != 0)
        n_bonds = unit.shape[1]
        for s in range(1, n_bonds):
            dots = np.sum(unit[:, :-s] * unit[:, s:], axis=2)         # (n_chains, n_bonds-s)
            dot_sums[s] += dots.sum()
            counts[s] += dots.size

    return {s: dot_sums[s] / counts[s] for s in sorted(dot_sums)}


def main():
    parser = argparse.ArgumentParser(description="Calculate the bond-bond correlation (BIBK).")
    parser.add_argument("--directory", required=True, help="Directory containing dump.<step>.txt files.")
    parser.add_argument("--nn", type=int, required=True, help="Number of monomers per polymer chain.")
    parser.add_argument("--init_step", type=int, default=0)
    parser.add_argument("--end_step", type=int, required=True)
    parser.add_argument("--dump_step", type=int, default=50000)
    parser.add_argument("--output", default="bibk.txt")
    args = parser.parse_args()

    snapshots = []
    for step in range(args.init_step, args.end_step + 1, args.dump_step):
        path = os.path.join(args.directory, f"dump.{step:09d}.txt")
        if not os.path.exists(path):
            continue
        coords = read_unwrapped_coords(path)
        if coords is not None and len(coords) >= args.nn:
            snapshots.append(split_into_chains(coords, args.nn))

    if not snapshots:
        print("Error: no valid trajectory data found.")
        return

    results = calculate_bibk(snapshots)
    with open(args.output, "w") as f:
        f.write("# s\t<b_i . b_{i+s}>\n")
        for s, corr in results.items():
            f.write(f"{s}\t{corr}\n")
    print(f"Analysis complete. Output written to {args.output}")


if __name__ == "__main__":
    main()
