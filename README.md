# MD simulations of liquid-crystal ordering in semiflexible polymers

Molecular dynamics simulations and analysis code from my 2025 Research Student Internship (RSI) with the
Nanomaterials Theory Institute, Center for Nanophase Materials Sciences (CNMS), **Oak Ridge National Laboratory**,
mentored by Dr. Jan-Michael Carrillo.

**Question:** under what conditions does a dense melt of short, stiff polymer chains go from a disordered
(isotropic) state to an ordered liquid-crystal (nematic or smectic) phase? Unlike the reference study
(Milchev *et al.*, 2019), every chain here starts from a **random, isotropic configuration**.

> **Published.** The molecular dynamics in this repo is part of
> J.-H. Lee, K. P. Kim, L. Ding, **M. Li**, M. C. Kim, K. Hyun, J. H. Kim, J.-M. Y. Carrillo, S.-k. Ahn,
> "Alignment switching in 3D-printed smectic liquid crystal elastomers,"
> *Nature Communications* **17**, 8530 (2026). [doi:10.1038/s41467-026-75368-z](https://doi.org/10.1038/s41467-026-75368-z)
>
> Its author contributions state that "L.D., M.L., and J.Y.C. performed the MD simulations." See
> [how this repo relates to the paper](#relation-to-the-published-paper).

<p align="center">
  <img src="results/order_parameters.png" alt="Nematic order S and biaxiality B versus time" width="820">
</p>

In the **Presented Results** run (the trajectory analysed on the poster), the nematic order parameter **S rises
from 0.02 to about 0.95**. The system goes from isotropic to a well-aligned nematic phase in about 1.5×10⁴ τ and
stays there to the end of the available trajectory (14 M steps, 2.8×10⁴ τ). The biaxiality B rises during the
transition and falls back to about zero once the nematic phase is uniaxial. The Langevin / Nosé–Hoover protocol
in [`simulation/langevin`](simulation/langevin) orders much more slowly. It forms local domains (snapshot 2), but
its global S is still only about 0.13 after 2×10⁵ τ (100 M steps).

| Isotropic start (t = 0) | Langevin, 100 M steps | DPD + shear, 10 M steps | DPD + shear restart, 20 M steps |
|:---:|:---:|:---:|:---:|
| <img src="results/snapshots/1_isotropic_start.png" width="190"> | <img src="results/snapshots/2_langevin_multidomain_100M.png" width="190"> | <img src="results/snapshots/3_dpd_shear_10M.png" width="190"> | <img src="results/snapshots/4_dpd_shear_restart_20M.png" width="190"> |

The poster is in [`docs/RSI_poster_2025.pdf`](docs/RSI_poster_2025.pdf).

## Relation to the published paper

The paper uses non-equilibrium MD to explain why 3D-printed smectic liquid-crystal elastomers switch their
mesogen alignment, perpendicular or parallel to the print direction, depending on shear rate. It uses the same
system simulated here. Its Methods and Supplementary Note 3 closely match this repo's inputs:

| Paper (Methods, Supplementary Note 3) | This repo |
|---|---|
| Mesogens of 8 connected LJ beads, after Milchev | `NN = 8` in [`genpoly.py`](simulation/langevin/genpoly.py) |
| 12,696 mesogens, 101,568 beads | `mm = 12696` |
| WCA non-bonded, FENE bonds | `pair_style lj/cut 2^(1/6)`, `bond_style fene` |
| Bending stiffness K<sub>bend</sub> = 96 k<sub>B</sub>T | `angle_style cosine`, `angle_coeff 1 96.0`, the same number. LAMMPS reads it in units of ε, and ε = 2 k<sub>B</sub>T at T = 0.5, so the units as written differ. |
| ρ = 0.8125 σ⁻³, T = 0.5, Δt = 0.002 τ | compression target `0.8125`, `T = 0.5`, `timestep 0.002` |
| DPD thermostat instead of Milchev's Langevin, so shear can be applied | [`simulation/dpd`](simulation/dpd), [`simulation/dpd-shear`](simulation/dpd-shear) (`dpd/tstat`) |
| Triclinic box, simple shear (NEMD) | `change_box all triclinic`, `fix deform xy erate` |
| Equilibrium MD up to 40,000 τ before shearing | Production runs of 10–20 M steps (20,000–40,000 τ); Presented Results reaches S ≈ 0.95 |
| Order parameter S from the Q-tensor | [`order_params.py`](analysis/python/order_params.py), [`qTensor.java`](analysis/java/src/analysis/qTensor.java) |

The paper does not publish its simulation or analysis code ("available from the corresponding author upon
request"). This repo holds my own inputs and analysis tools from the project. Parts of the published workflow
that go beyond this repo:

- **Barostat.** Independent Nosé–Hoover barostats hold P<sub>xy</sub>, P<sub>xz</sub> and P<sub>yz</sub> at zero
  so the smectic layers can tilt. `simulation/dpd-shear` uses a triclinic box without this barostat.
- **Shear sweep.** About 100 independent runs from different initial layer orientations, swept over shear rate.
  The repo has a single rate (γ̇ = 10⁻³ τ⁻¹), with flow along x and gradient along y; the paper puts the gradient
  along z.
- **Smectic analysis.** τ₁ comes from an FFT of mesogen centres of mass. The paper also reports the layer tilt θ
  (director against layer normal) and flow alignment P₂(cos ψ). The repo's τ uses a fixed layer spacing on bead
  positions, and the repo computes neither θ nor P₂(cos ψ).

---

## My role

During the internship I:

- wrote the Java analysis suite (chain data model, R<sub>g</sub>, ⟨r²(s)⟩, bond correlation, MSD, P(q), Q-tensor)
  and the Python analysis scripts, and adapted an existing C/MPI MSD code from the group;
- built the LAMMPS input scripts and SLURM workflow, starting the chains from a random state rather than the
  ordered start of the reference study;
- tested about ten simulation setups before settling on the four-stage protocol (compression to ρ = 0.8125, then
  10⁷-step production);
- with my mentor, compared the Langevin and DPD-thermostat approaches, presented the results as a poster and a
  group talk, and began the follow-up shear simulations.

## Model

A coarse-grained Kremer–Grest bead-spring model in LJ units, run with [LAMMPS](https://www.lammps.org):

| | |
|---|---|
| System | 12,696 chains × 8 beads = **101,568 beads**, periodic cube |
| Non-bonded | WCA (purely repulsive LJ, r<sub>c</sub> = 2<sup>1/6</sup> σ) |
| Bonds | FENE, K = 30 ε/σ², R₀ = 1.5 σ |
| Stiffness | cosine angle potential, K<sub>θ</sub> = 96 ε (semiflexible chains) |
| State point | number density ρ = 0.8125 σ⁻³, T = 0.5 ε/k<sub>B</sub>, Δt = 0.002 τ |

**Protocol** (`in.run`):

1. **Compress.** Random-walk chains generated at ρ = 0.005 by `genpoly.py` are squeezed to ρ = 0.8125 with
   `fix deform` under a Langevin thermostat and `nve/limit`.
2. **Thermalize** with soft dynamics.
3. **Minimize** the energy with the full potentials.
4. **Production** for 10⁷ or more steps, with dumps of coordinates, images and restart files. The variants
   differ in this stage only.

| Directory | Production thermostat | Notes |
|---|---|---|
| [`simulation/langevin`](simulation/langevin) | Nosé–Hoover NVT | 10 M steps, then `in.restart` continues another 90 M |
| [`simulation/dpd`](simulation/dpd) | DPD (`dpd/tstat`) | Restarts the Langevin state with a momentum-conserving thermostat |
| [`simulation/dpd-shear`](simulation/dpd-shear) | DPD + steady shear (`fix deform xy erate 0.001`) | Triclinic box; `in.restart` continues it |
| [`simulation/dpd-monomer`](simulation/dpd-monomer) | DPD | N = 1 control: 12,696 unbonded beads at the same density, a free-diffusion reference for MSD |

## Analysis

Every tool reads the LAMMPS dumps written to `coord/dump.<step>.txt` and uses the **unwrapped** coordinates.
The column layout is read from each file's `ITEM: ATOMS` header. The Java, Python and C MSD implementations give
identical results on the same snapshots.

The Python MSD splits the snapshots into contiguous chunks, one per SLURM job, and pairs snapshots only within a
chunk. The longest lag it measures is therefore one chunk's span; use the C or Java version for the longest lags.

| Quantity | Python | Java | C |
|---|---|---|---|
| Nematic order S, biaxiality B, smectic τ (Q-tensor) | `order_params.py` | `qTensor` | |
| Mean-squared displacement ⟨Δr²(t)⟩ | `calculate_msd.py` (SLURM array) | `MSD_MON` | `msd.c` (MPI) |
| Bond–bond correlation ⟨**b**ᵢ·**b**ᵢ₊ₛ⟩ | `calculate_bibk.py` | `BIBK` | |
| Internal distances ⟨r²(s)⟩ | | `R2S` | |
| Radius of gyration ⟨R<sub>g</sub>²⟩ | | `RG2com` | |
| Single-chain form factor P(q) | | `POQ` | |

**Order parameters.** For each chain, take the unit end-to-end vector **u** and build

$$Q_{\alpha\beta} = \left\langle \tfrac{3}{2}\, u_\alpha u_\beta - \tfrac{1}{2}\, \delta_{\alpha\beta} \right\rangle .$$

Its largest eigenvalue is **S**, and the matching eigenvector is the director **n**. The biaxiality
B = (λ₂ − λ₁)/2 comes from the two smaller eigenvalues. The smectic order parameter is
τ = |⟨exp(2πi **r**·**n** / d)⟩|, where d is the layer spacing.

The Java `qTensor` is a simpler variant. It builds Q from individual **bond** vectors rather than end-to-end
vectors and reports one S averaged over every snapshot in the range. The Python script reports S, B and τ per
snapshot.

### Running it

```bash
# Python (pip install -r requirements.txt)
cd analysis/python
python order_params.py ../../simulation/langevin/coord --nn 8          # -> order_params.txt
python order_params.py --file ../../simulation/langevin/coord/dump.010000000.txt
python calculate_bibk.py --directory ../../simulation/langevin/coord --nn 8 --end_step 10000000
sbatch run_msd.sh                                   # 32-job array writes msd_part_*.txt
python calculate_msd.py merge --directory <coord>   # after all array jobs finish

# Java 17 (no external dependencies)
cd analysis/java
javac -d out $(find src -name '*.java')
java -cp out Main < params.example        # parameters: NN, directory, initStep, endStep, analysis

# C / MPI
cd analysis/c-msd
make && srun -n 32 ./msd_analyzer < in.msd    # in.msd: dump interval, step range, dt, atom types

# Regenerate the figure
python results/plot_order_params.py
```

### Simulations

```bash
cd simulation/langevin
python genpoly.py                  # writes polymer.dat
sbatch run.sh                      # set LMP=/path/to/lmp; the scripts were written for ORNL's Andes cluster
sbatch run_restart.sh              # continue from prod.restart2
```

## Repository layout

```
simulation/   LAMMPS inputs (in.run, in.restart), chain generator, SLURM scripts
analysis/
  python/     order parameters, MSD, bond correlation (lammps_dump.py is a shared reader)
  java/       multithreaded analysis suite (core/ data model, analysis/ observables)
  c-msd/      MPI mean-squared-displacement analyzer
results/      order-parameter tables, figure and plotting script, snapshots from LAMMPS dump image
docs/         RSI poster
```

The raw trajectories (about 15 GB per run) are not included.

## References

- J.-H. Lee, K. P. Kim, L. Ding, M. Li, M. C. Kim, K. Hyun, J. H. Kim, J.-M. Y. Carrillo, S.-k. Ahn, "Alignment
  switching in 3D-printed smectic liquid crystal elastomers," *Nature Communications* **17**, 8530 (2026).
  https://doi.org/10.1038/s41467-026-75368-z
- A. Milchev, A. Nikoubashman, K. Binder, "The smectic phase in semiflexible polymer materials: A large scale
  molecular dynamics study," *Computational Materials Science* **166**, 230–239 (2019).
- J. Choi, …, S.-k. Ahn, "Direct-Ink-Written Cholesteric Liquid Crystal Elastomer with Programmable
  Mechanochromic Response," *Adv. Funct. Mater.* **34**, 2310658 (2024).

## Acknowledgements

This work was performed at the Center for Nanophase Materials Sciences, a U.S. Department of Energy Office of
Science User Facility at Oak Ridge National Laboratory. It used resources of the Oak Ridge Leadership Computing
Facility (the simulations ran on the Andes cluster). It was supported in part by an appointment to the ORNL
Research Student Internships Program, sponsored by the U.S. Department of Energy and administered by the Oak Ridge
Institute for Science and Education.
