# Strand A (VASP constrained MD): compact extract instead of the raw output (2026-12-18)

The 52 windows × 40 000 steps make OUTCARs of about 9 GB each. `extract_aimd.py` takes out everything we use from
them, so only the extract (about 2 GB for all 52 windows) has to be shared. It reads the run directories and changes nothing in them.

## Run
```bash
python3 extract_aimd.py /checkpoint/.../2026-11-17_ABC-threesteps/A/vasp/production aimd_extract --jobs 8
tar czf aimd_extract.tar.gz aimd_extract
```
- Needs Python 3 and NumPy only.
- Takes about 15 min per complete window (9 GB OUTCAR), so about 1.5 h for all 52 with `--jobs 8`; each job uses up to about 0.5 GB RAM.
- Quick check first on one window: `--only 4x4ad_nCO_00/k00` (writes `aimd_extract/summary.csv` plus that window).
- Restarts are handled: each window's `part_0000`, `part_0001`, … (from `run_vasp.py`) are read in order, then the
  window directory itself. Plain or `.gz` OUTCAR/OSZICAR/REPORT both work. A step still being written is skipped, so
  it can also be run before every window has finished.

**Please keep the raw window directories until we confirm the extract is complete.**

## What it writes, per window (`aimd_extract/<system>/<window>/`)
| file | content |
|---|---|
| `steps.csv.gz` | one row per MD step, all segments joined: target and C position and force (every step), h, C–target distance, FBIAS wall force on the target, TOTEN / E(σ→0) / EKIN / T / ETOTAL, E-fermi, vacuum levels, dipole, stress, drift, SCF steps and convergence, s/step, max force, fixed-atom drift, and every value REPORT prints per step |
| `frames.npz` | all atoms, positions and forces every 10 steps (5 fs) plus the last step of each segment |
| `meta.json` | INCAR, index_map, run/completed/failed/restart json, per segment: step counts in OUTCAR/OSZICAR/REPORT, velocity initialisation, restart-boundary check, VASP version, warnings |
| `files/` | inputs (no POTCAR, its TITEL lines instead), final CONTCAR; per segment: POSCAR, CONTCAR, INCAR, **complete** OSZICAR and REPORT (gz), OUTCAR header (all parameters) and tail, vasp.out/vasp.err head and tail |

`aimd_extract/summary.csv` has one line per window: steps, complete/failed, unconverged SCF steps, step-count
mismatches, mean F_z after 2 ps, T, C–target maximum, fixed-atom drift.

## Against the 2026-11-13 "Please send back" list
| asked for | in the extract |
|---|---|
| OUTCAR (or vasprun.xml) | every quantity we use, per step, in `steps.csv.gz`; all-atom forces in `frames.npz`; header and tail kept |
| XDATCAR | target and C every step, all atoms every 5 fs (`frames.npz`) |
| OSZICAR | complete (gz) and parsed |
| REPORT (wCO: C–target every step) | complete (gz) and parsed |
| CONTCAR, INCAR | every segment |
| job log | vasp.out / vasp.err head and tail per segment |

Please also send, as last time, `review/vasp_md.csv`, the Slurm accounting for the VASP jobs and a note of any
failed or restarted windows. If whole-system frames at every step are wanted later, `--stride 1` gives them (10× the frame size).
