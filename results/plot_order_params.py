"""Plot nematic order S and biaxiality B versus time for both runs."""
import os

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DT = 0.002  # LAMMPS timestep (LJ time units)

runs = [
    ("order_params_presented_results.txt", "Presented Results", "#1f77b4"),
    ("order_params_langevin.txt", "simulation/langevin (+ restart)", "#d62728"),
]

fig, (ax_s, ax_b) = plt.subplots(1, 2, figsize=(10, 3.8))
for name, label, color in runs:
    step, b, s, _ = np.loadtxt(os.path.join(HERE, name), unpack=True)
    keep = step > 0                     # log axis: drop t = 0
    t, b, s = step[keep] * DT, b[keep], s[keep]
    ax_s.plot(t, s, color=color, lw=1.6, label=label)
    ax_b.plot(t, b, color=color, lw=1.6, label=label)

ax_s.set(xlabel=r"time $t$ ($\tau$)", ylabel="nematic order $S$", ylim=(0, 1), xscale="log")
ax_b.set(xlabel=r"time $t$ ($\tau$)", ylabel="biaxiality $B$", xscale="log")
for ax in (ax_s, ax_b):
    ax.grid(alpha=0.3)
ax_s.legend(frameon=False, loc="center left")
fig.suptitle("Isotropic-to-nematic ordering of semiflexible 8-mers ($\\rho = 0.8125$)")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "order_parameters.png"), dpi=150)
print("wrote order_parameters.png")
