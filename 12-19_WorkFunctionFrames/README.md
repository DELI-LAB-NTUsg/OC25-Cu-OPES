# Cu dissolution frames for work-function evals

There are 200 frames of a Cu(100)/water interface where one Cu atom (the "target") leaves the surface into the
water. This happens with and without a CO bound to it, as a [CuCO] unit. Each frame is one extended-XYZ file
(ASE `read`). `frames.csv` lists every frame with its metadata.

What we would like to see is how the work function changes with the height h of the target Cu, and with and without CO.

## The cells

- A Cu(100) slab at the bottom with about 12 Å of water on top of it, then vacuum above the water. Below the slab is
  vacuum as well, through the periodic image.
- The work function we are after is the one on the **water side**. The bare bottom face gives a clean Cu(100)
  reference in the same calculation.
- The cells are neutral. The bottom layers were frozen in the MD.

## The two sets

| Folder | Frames | Cell | Atoms | h range (Å) | Source | Labels |
|---|---|---|---|---|---|---|
| `aimd/` | 104 | 4×4, 4 layers, 10.11 × 10.11 Å | 166–187 | 1.70–6.30 | VASP AIMD | DFT energy and forces of that MD step |
| `esen/` | 96 | 8×8, 6 layers, 20.22 × 20.22 Å | 875–876 | 1.54–10.04 | eSEN-OC25 unbiased MD | structure only |

**`aimd/`: constrained-height AIMD.**
- The height h of the target Cu is held fixed in 13 windows: 1.75 → 6.25 Å going up, then 5.50 → 1.75 Å coming down.
  Each window runs 20 ps at 300 K.
- There are 4 systems:
  - `4x4ad_nCO`: bare Cu
  - `4x4ad_wCO`: [CuCO]
  - `4x4adcs_nCO`: bare Cu with 1 Cs⁺ in the water
  - `4x4adcs_wCO`: [CuCO] with 1 Cs⁺ in the water
- Each window gives 2 frames: one at about 10 ps and the last one, at about 20 ps.
- `energy` (VASP TOTEN, eV) and `forces` (eV/Å) are the DFT values for that MD step. The force on the target is the
  raw DFT force; the MD constraint is not included.
- DFT settings (the OC25 level of theory):
  - RPBE-D3 (`GGA = RP`, `IVDW = 11`), ENCUT 400 eV, PREC Normal, ISMEAR 0, SIGMA 0.1, ISPIN 1, LASPH, LREAL Auto, EDIFF 1E-5
  - Dipole correction along z: `LDIPOL = .TRUE.`, `IDIPOL = 3`, `DIPOL = 0.5 0.5 0.5`
  - k-points 4×4×1 (OC25 rule: round(40/a), round(40/b), 1)

**`esen/`: unbiased eSEN MD.**
- The 8×8 runs start with the target Cu in solution, and it later lands back on the surface as an adatom.
- The frames are split into height bins of 10 frames per condition: adatom (h ≤ 2.25 Å), 2.25–4, 4–6, 6–8 and > 8 Å.
  The exception is nCO 2.25–4 Å, which has 6 frames, because a landing passes through that range in about 1 ps.
- The frames are spread over 20 runs per condition, with frames from the same run at least 50 ps apart.
- 40 of these frames (`bader_frame` set) already have DFT single points at the same settings (k-points 2×2×1),
  with Bader charges. There, DFT puts the dissolved Cu at +0.7–0.8 e, so it is in solution as Cu⁺.
- In 3 wCO adatom frames the CO has left the target and sits elsewhere on the surface (`d_C_target` > 3 Å).

## Metadata (`frames.csv` and the extxyz header)

| Key | Meaning |
|---|---|
| `source` | `VASP_AIMD` or `eSEN_unbiased_MD` |
| `system`, `window` | run name; AIMD window, e.g. `k03_up_h4.00` |
| `cond` | `nCO` (bare Cu) or `wCO` (with CO) |
| `n_Cs` | number of Cs⁺ in the water |
| `t_ps` | time in the run (AIMD: time in the window) |
| `h` | z(target) − mean z of the other top-layer Cu (Å) |
| `target_index` | 0-based index of the target Cu in the file |
| `C_index`, `O_CO_index` | 0-based indices of the CO's C and O; −1 if there is no CO |
| `d_C_target` | C–target distance (Å); −1 if there is no CO |
| `n_adatoms`, `n_vacancies` | eSEN frames: adatoms and top-layer vacancies, including the target |
| `bader_frame` | eSEN frames that already have a DFT single point + Bader (our numbering) |
