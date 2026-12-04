"""Orientational order parameters for semiflexible polymer chains.

For every chain the unit end-to-end vector u is computed, and the order tensor

    Q_ab = < (3 u_a u_b - delta_ab) / 2 >

is averaged over all chains and diagonalised. The largest eigenvalue is the
nematic order parameter S, its eigenvector is the director n, and the
biaxiality B is half the difference between the two smaller eigenvalues. The
smectic order parameter tau = |< exp(i 2 pi (r . n) / d) >| measures layering
along the director for a layer spacing d.

Usage:
    python order_params.py <coord_dir> [--nn 8] [--layer_spacing 3.5] [--num_files 200]
    python order_params.py --file <dump.<step>.txt>      # a single snapshot
"""
import argparse
import glob
import os

import numpy as np

from lammps_dump import read_unwrapped_coords, split_into_chains, timestep_from_path

DEFAULT_NN = 8               # monomers per chain
DEFAULT_LAYER_SPACING = 3.5  # smectic layer spacing d; tune from the S(q) peak


def nematic_order(chains):
    """Return (S, two smaller eigenvalues, director) from end-to-end vectors."""
    vecs = chains[:, -1] - chains[:, 0]
    norms = np.linalg.norm(vecs, axis=1, keepdims=True)
    unit = np.divide(vecs, norms, out=np.zeros_like(vecs), where=norms > 1e-12)

    Q = 1.5 * np.einsum("ia,ib->ab", unit, unit) / len(unit) - 0.5 * np.eye(3)
    eigvals, eigvecs = np.linalg.eigh(Q)   # ascending
    return eigvals[-1], eigvals[:-1], eigvecs[:, -1]


def biaxiality(smaller_eigvals):
    """Half the difference of the two smaller eigenvalues of Q."""
    return (smaller_eigvals[1] - smaller_eigvals[0]) / 2.0


def smectic_order(positions, director, layer_spacing):
    if layer_spacing <= 0 or len(positions) == 0:
        return 0.0
    q0 = 2 * np.pi / layer_spacing
    return np.abs(np.mean(np.exp(1j * q0 * np.einsum("ia,a->i", positions, director))))


def process_file(path, nn=DEFAULT_NN, layer_spacing=DEFAULT_LAYER_SPACING):
    """Return (B, S, tau) for one dump file, or None if it cannot be read."""
    coords = read_unwrapped_coords(path)
    if coords is None or len(coords) < nn:
        print(f"No valid atom data found in {path}.")
        return None
    s, smaller, director = nematic_order(split_into_chains(coords, nn))
    return biaxiality(smaller), s, smectic_order(coords, director, layer_spacing)


def process_directory(directory, num_files=200, **kwargs):
    files = sorted(glob.glob(os.path.join(directory, "dump.*.txt")), key=timestep_from_path)
    if not files:
        print("No dump files found in the directory.")
        return []
    # Evenly spaced over the whole trajectory, always including the first and last file
    idx = np.unique(np.linspace(0, len(files) - 1, min(num_files, len(files))).round().astype(int))
    selected = [files[i] for i in idx]
    print(f"Found {len(files)} dump files. Processing {len(selected)} files...")

    results = []
    for path in selected:
        values = process_file(path, **kwargs)
        if values is not None:
            results.append((timestep_from_path(path), *values))
    return results


def main():
    parser = argparse.ArgumentParser(description="Nematic (S), biaxial (B) and smectic (tau) order parameters.")
    parser.add_argument("directory", nargs="?", help="Directory of dump.<step>.txt files.")
    parser.add_argument("--file", help="Analyse a single dump file instead of a directory.")
    parser.add_argument("--nn", type=int, default=DEFAULT_NN, help="Monomers per chain.")
    parser.add_argument("--layer_spacing", type=float, default=DEFAULT_LAYER_SPACING)
    parser.add_argument("--num_files", type=int, default=200, help="Evenly spaced snapshots to analyse.")
    parser.add_argument("--output", default="order_params.txt")
    args = parser.parse_args()
    opts = dict(nn=args.nn, layer_spacing=args.layer_spacing)

    if args.file:
        values = process_file(args.file, **opts)
        if values is not None:
            b, s, tau = values
            print(f"Order parameters for {os.path.basename(args.file)}:")
            print(f"  Biaxiality B = {b:.4f}\n  Nematic S    = {s:.4f}\n  Smectic Tau  = {tau:.4f}")
        return

    if not args.directory or not os.path.isdir(args.directory):
        parser.error("give a coord directory or --file")

    results = process_directory(args.directory, num_files=args.num_files, **opts)
    if not results:
        print("No results were generated. Check the dump files and directory.")
        return
    with open(args.output, "w") as f:
        f.write("# Timestep\tBiaxiality_B\tNematic_S\tSmectic_Tau\n")
        for step, b, s, tau in results:
            f.write(f"{step}\t{b:.4f}\t{s:.4f}\t{tau:.4f}\n")
    print(f"Processed {len(results)} files. Results written to {args.output}")


if __name__ == "__main__":
    main()
