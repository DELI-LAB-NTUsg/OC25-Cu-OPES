# Cu dissolution with OC25: package of 2026-12-08

| Folder | What | Status |
|---|---|---|
| `OPES_legs/` | final eSEN-OC25 OPES on Cu(100) 8×8, ± CO, leg 2 of two: adatom ↔ solution; 10 walkers × 5 ns | ready (leg 1, lattice ↔ adatom, is not sampled) |
| `Unbiased_MD/` | unbiased eSEN-OC25 MD on the same cells: dissolved Cu / [CuCO] until it lands (40 runs), CO with 0–4 adatoms (30 × 2.5 ns), adatom/vacancy pairs without CO (8 × 5 ns) | ready |

---

## OPES, leg 2: adatom ↔ solution (`OPES_legs/`)

### Why legs, and why only leg 2
In the 12 ns EXPLORE runs of the last package, one walker going all the way from the lattice into solution does not
converge at the lattice end: after an exit the Cu has to find a vacancy again, and every return reshapes the surface.
We therefore split the path at the adatom: **leg 1** lattice ↔ adatom and **leg 2** adatom ↔ solution, each with its
own walls, and join them at the adatom basin (ΔF(lattice → solution) = ΔF₁ + ΔF₂).

Leg 2 is tested and ready (below). We are not sampling leg 1: in our tests the surface reorganises around the vacancy
within tens of ps (a neighbour slides into it, or the whole row relaxes), after which a bias on the target's height
cannot bring the Cu back. No leg 1 package will follow.

- **Leg 2, adatom ↔ solution**: the target starts as an adatom; a floor at 1.25 Å keeps it out of the surface and a
  ceiling at 8 Å keeps it from spending its time far out in the solution.

Leg 2 uses **standard OPES (`OPES_METAD`)**, not EXPLORE: in our tests EXPLORE crossed often but its free-energy
estimate kept jumping by ±0.5–1 eV, while standard OPES gave a smooth, converging estimate.

### Systems (`targets.csv`)
The same Cu(100) 8×8, 6-layer cells as last time (384 Cu, bottom 2 layers = 128 Cu fixed via `move_mask`, cell
20.22 × 20.22 Å, 12 Å water, neutral), 5 starts per condition, same targets (PLUMED, 1-based: starts 00–04 → 56, 32,
86, 212, 146; carbon 385 in wCO).

- **Structures** (`leg2_adatom_solution/structures/EQ_adatom_cu100_8x8_<nCO|wCO>_<00–04>.xyz`): built from the same
  10 cells as the last package. The target was lifted out of its site into a hollow 5.36 Å (sideways) away from its own vacancy, so the
  vacancy is not next to it; in wCO the CO moved with it and sits on top. Then relaxed with eSEN (FIRE, 0.1 eV/Å,
  target and CO held) and run 20 ps of Langevin MD at 300 K with walls keeping the target between 1.25 and 2.5 Å (no
  OPES). Checked at the end: target height 1.49–1.98 Å, no other Cu out of the surface, 63 Cu in the top layer and 64
  in the second, C–target 1.79–2.05 Å (wCO), water intact. The files carry velocities and the fixed atoms.

### PLUMED (`leg2_adatom_solution/plumed/plumed_leg2_<nCO|wCO>_<00–04>.dat`; no comment lines on purpose)
Each file is the PLUMED file of the same start from the last package with only these changes: `OPES_METAD_EXPLORE`
→ `OPES_METAD`, BARRIER 3.0 → 2.5, the two wall lines below added, and their values added to PRINT.
CVs, groups, the floor/ceiling/CO walls of last time, PACE, SIGMA_MIN, state and COLVAR strides are unchanged.

| | Leg 2: adatom ↔ solution |
|---|---|
| Method | `OPES_METAD`, **BARRIER 2.5 eV** |
| Biased CVs | `height.z`, `cno` (as last time) |
| PACE, SIGMA_MIN, TEMP | 200, 0.05, 0.05, 300 |
| Walls of last time | `height.z` ≥ −0.75 Å (κ 500), ≤ 10 Å (κ 10); wCO: C–target ≤ 2.3 Å (κ 2000) |
| New walls | `adfloor`: `height.z` ≥ 1.25 Å, κ 500 eV/Å²; `adceil`: `height.z` ≤ 8.0 Å, κ 500 eV/Å² |
| Extra in COLVAR | `adfloor.bias`, `adceil.bias` |

The walls only act on the target's height; the rest of the surface (other Cu, the vacancy) is left to the dynamics.

### MD (as in the last package)
- eSEN-sm-conserving-all-oc25, Langevin NVT, 300 K, **timestep 0.5 fs** (PACE and the state stride assume 0.5 fs),
  same thermostat, PLUMED driver and water watchdog as in your previous campaign.
- Start OPES directly from the given structures (all are equilibrated and carry their velocities).
- **Length: 5 ns per walker** (10 000 000 steps), 10 walkers (2 conditions × 5 starts).
- Please keep the runs extendable: the checkpoint (last frame with velocities) and the full OPES state (`State.data`,
  `Kernels.data`) of every walker at 5 ns. 5 ns is a multiple of the state stride (100 ps).
- Please keep: COLVAR, Kernels.data, State.data (all stored states), all-atom frames every 10 ps, MD logs, water
  checks.

### Water check (`water_check.py`, the same file as last time; needs ASE and SciPy)
1. Before launching (all 10 structures print `clean`, checked): `python water_check.py <structure.xyz>`
2. During the run: `dyn.attach(WaterWatchdog(atoms, dyn), interval=2000)` (every 1 ps at 0.5 fs).
3. Restart rule as last time: roll back at least 50 ps before the step it reports, new thermostat seed, log every
   break and restart; stop a walker after three breaks and let us know.

### What we tested (GAAS, eSEN, ~1.35 ns per run, start 00)
- All 10 PLUMED files load in the ASE PLUMED driver and give the expected values at step 0 (target height, new
  walls 0).
- Leg 2 as in this package (only the state stride and the extra PRINT columns differed): 4–5 trips adatom → solution
  and back per walker; adatom → solution barrier 1.76 eV (nCO, flat from 0.7 ns) and 1.19 eV (wCO, still settling
  at 1.1 ns).

### Please send back
Per walker: COLVAR, State.data, Kernels.data, the last frame with velocities, frames every 10 ps, MD log, water-check
output, and a note of any restarts.

---

## Unbiased MD (`Unbiased_MD/`)

### What it is for
Timescales that the biased runs cannot give directly: how long a dissolved Cu (bare or as [CuCO]) stays in solution
and how many waters it holds, how fast adatoms, vacancies and CO move on the surface, and whether CO is pinned by
adatoms. No OPES anywhere; the only bias is an upper wall that keeps the dissolved Cu in the water (set U1).

### Systems (`frames.csv`: one row per run, with target, carbon, starting height, adatom/vacancy count, origin)
The same Cu(100) 8×8×6 cells, atom order, fixed bottom 128 Cu and targets as `OPES_legs/` (starts 00–04 → PLUMED 56,
32, 86, 212, 146; carbon 385 in wCO). The 78 starting frames were taken from our earlier eSEN runs on these cells (your
12 ns EXPLORE runs and our GAAS OPES runs), one frame per separate visit of the state, spread over as many runs and
times as possible. Every file carries its positions, velocities and fixed atoms; all were checked: same cell and
atom order as the original cell of that start, water intact, target height as listed.

| Set | Runs | Start | CO | Length |
|---|---|---|---|---|
| `U1_solution/` | 20 nCO + 20 wCO | target Cu dissolved, 5.0–8.3 Å above the surface (wCO: CO still bound, C–Cu 1.65–2.07 Å); the only surface defect is the target's own vacancy | free (no tether) | until 100 ps after it lands, at most 3 ns |
| `U2_CO_adatoms/` | 30: 9 each for 0 and 1 adatom, 4 each for 2, 3 and 4 adatoms on the surface (`U2_k<n>_*`) | target in the lattice or an adatom, CO adsorbed on or next to it | free (no tether) | 2.5 ns |
| `U3_nCO_pairs/` | 4 each for 1 and 2 adatom/vacancy pairs | no CO | – | 5 ns |

### PLUMED (`<set>/plumed/`, one file per run; no comment lines on purpose)
Each file is the B file of the same start (last package) with the OPES line and the floor (`lwall`) removed. CVs,
groups, PRINT and FLUSH strides are unchanged.
- U1: `uwall` keeps only `height.z` ≤ 10 Å (κ 10), as before; the C–target wall is removed, so the CO can leave.
  `plumed_eq_<name>.dat` additionally holds the target at its starting height (`hold: RESTRAINT ARG=height.z AT=<h0>
  KAPPA=20.0`).
- U2, U3: no bias at all; the file only prints the CVs to COLVAR.

### MD
- eSEN-sm-conserving-all-oc25, Langevin NVT, 300 K, timestep 0.5 fs, same thermostat and PLUMED driver as before.
- Start from the given velocities.
- **U1**: 5 ps (10 000 steps) with `plumed_eq_<name>.dat`, then switch to `plumed_<name>.dat` (new COLVAR) for the
  production run, with the stop rule in `landing_stop.py`:
  `dyn.attach(LandingStop(atoms, dyn, target, top), interval=2000)`. It stops 100 ps after the Cu has stayed below
  2.25 Å for 10 ps, or at 3 ns (6 000 000 steps), and writes the landing time to `stop.state` (please save it as
  `landing.json`). The runs are short and of unequal length, so please run them one after another on each GPU (take
  the next frame when one finishes, alternating nCO and wCO).
- **U2**: 2.5 ns per run (5 000 000 steps). **U3**: 5 ns per run (10 000 000 steps).
- Total 115 ns for U2 + U3 (30 × 2.5 ns + 8 × 5 ns), and about 25–40 ns for U1 (most runs should land within
  0.1–1 ns; at most 120 ns if none land).
- Please save all-atom frames **every 1 ps** (we need hop rates) and COLVAR as given.

### Water check (`water_check.py`, same file)
- U2, U3: as in `OPES_legs/` (roll back at least 50 ps, new seed, log it; stop after three breaks).
- U1: **do not roll back**. If the watchdog stops a U1 run, keep everything up to the stop and let us know: a water
  splitting at the dissolved Cu (Cu–H + OH⁻) is one of the outcomes we want to count.

### Please send back
Per run: COLVAR (eq and production for U1), frames every 1 ps, the last frame with velocities, MD log, `landing.json`
(U1), water-check output, and a note of any restarts or stops.
