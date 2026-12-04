"""Mean-squared displacement of monomers, split across SLURM array jobs.

Usage:
    python calculate_msd.py calculate --directory coord/ --end_step 14000000 --job_id 0 --num_jobs 32
    python calculate_msd.py merge --directory coord/
"""
import argparse
import glob
import os
from collections import defaultdict

import numpy as np

from lammps_dump import read_unwrapped_coords, timestep_from_path

def calculate_msd_for_chunk(file_paths):
    """Calculates Mean-Squared Displacement for a subset of snapshots."""
    print(f"Calculating MSD for a chunk of {len(file_paths)} snapshots...")
    loaded = [(fp, read_unwrapped_coords(fp)) for fp in file_paths]
    loaded = [(fp, c) for fp, c in loaded if c is not None and c.size > 0]
    paths = [fp for fp, _ in loaded]
    all_coords = [c for _, c in loaded]

    n_snapshots = len(all_coords)
    if n_snapshots < 2:
        print("Warning: Fewer than 2 valid snapshots in this chunk. No MSD data produced.")
        return []

    n_atoms = all_coords[0].shape[0]
    msd_data = []

    for i in range(n_snapshots):
        for j in range(i + 1, n_snapshots):
            # Extract timestep from filename
            t_i = timestep_from_path(paths[i])
            t_j = timestep_from_path(paths[j])
            dt = abs(t_j - t_i)

            # Calculate squared displacement for this pair of snapshots
            displacement = all_coords[j] - all_coords[i]
            sq_displacement = np.sum(displacement**2)

            msd_data.append((dt, sq_displacement, n_atoms))
    return msd_data

def merge_msd_files(directory):
    """Merges partial MSD files into a final msd.txt."""
    print("Merging partial MSD files...")
    partial_files = glob.glob(os.path.join(directory, 'msd_part_*.txt'))
    if not partial_files:
        print("Error: No partial MSD files ('msd_part_*.txt') found to merge.")
        return

    # Use a dictionary to sum displacements and counts for each timestep (dt)
    # Format: {dt: [total_squared_displacement, total_atom_count]}
    msd_sums = defaultdict(lambda: [0.0, 0])

    for filepath in partial_files:
        with open(filepath, 'r') as f:
            for line in f:
                dt, sq_disp, count = line.split()
                msd_sums[int(dt)][0] += float(sq_disp)
                msd_sums[int(dt)][1] += int(count)

    # Calculate the final average MSD and sort by timestep
    final_msd = []
    for dt, (total_sq_disp, total_count) in msd_sums.items():
        if total_count > 0:
            avg_msd = total_sq_disp / total_count
            final_msd.append((dt, avg_msd))

    final_msd.sort()

    # Write the final result and clean up
    output_path = os.path.join(directory, 'msd.txt')
    with open(output_path, 'w') as f:
        for dt, avg_msd in final_msd:
            f.write(f"{dt} {avg_msd}\n")
    print(f"MSD merge complete. Final result in {output_path}")

    # Clean up partial files
    for filepath in partial_files:
        os.remove(filepath)
    print("Removed partial msd_part_*.txt files.")


def main():
    parser = argparse.ArgumentParser(description="Calculate or merge MSD from LAMMPS trajectory data.")
    parser.add_argument('mode', choices=['calculate', 'merge'], help="Mode of operation: 'calculate' partial MSDs or 'merge' them.")
    parser.add_argument('--directory', default='.', help="Directory containing dump files or partial MSD files.")
    parser.add_argument('--init_step', type=int, default=0, help="Initial timestep to include in analysis.")
    parser.add_argument('--end_step', type=int, help="Final timestep to include in analysis.")
    parser.add_argument('--job_id', type=int, default=0, help="Current job ID (e.g., from SLURM_ARRAY_TASK_ID).")
    parser.add_argument('--num_jobs', type=int, default=1, help="Total number of parallel jobs.")

    args = parser.parse_args()

    if args.mode == 'calculate':
        if args.end_step is None:
            parser.error("--end_step is required for 'calculate' mode.")

        all_files = sorted(glob.glob(os.path.join(args.directory, 'dump.*.txt')), key=timestep_from_path)

        files_to_process = [f for f in all_files if args.init_step <= timestep_from_path(f) <= args.end_step]

        # Distribute files among parallel jobs
        chunk_size = (len(files_to_process) + args.num_jobs - 1) // args.num_jobs
        start = args.job_id * chunk_size
        end = min(start + chunk_size, len(files_to_process))
        my_files = files_to_process[start:end]

        if not my_files:
            print(f"Job {args.job_id} has no files to process.")
            return

        # Calculate MSD for this job's chunk of files
        results = calculate_msd_for_chunk(my_files)

        output_file = os.path.join(args.directory, f"msd_part_{args.job_id}.txt")
        with open(output_file, 'w') as f:
            for dt, sq_disp, count in results:
                f.write(f"{dt} {sq_disp} {count}\n")

        print(f"Job {args.job_id} finished. Partial results written to {output_file}")

    elif args.mode == 'merge':
        merge_msd_files(args.directory)

if __name__ == '__main__':
    main()
