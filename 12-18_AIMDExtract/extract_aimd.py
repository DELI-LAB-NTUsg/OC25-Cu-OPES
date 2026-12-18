#!/usr/bin/env python3
"""Compact extract of the strand-A VASP constrained MD (52 windows), so the multi-GB OUTCARs do not have to be shipped.
Needs Python 3 and NumPy only. Reads, never changes, the run directories.

    python3 extract_aimd.py <production_dir> <out_dir> [--stride 10] [--jobs 8] [--only <text>]
    e.g. python3 extract_aimd.py A/vasp/production aimd_extract --jobs 8
         tar czf aimd_extract.tar.gz aimd_extract

A window is any directory below <production_dir> with inputs/index_map.txt (or index_map.txt). Its segments are read
in order: part_0000, part_0001, ... (archived by run_vasp.py at each restart), then the window directory itself (the
last, possibly still running, segment). OUTCAR, OSZICAR and REPORT may be plain or .gz. A step that is still being
written is skipped. Per window, <out_dir>/<system>/<window>/ gets:

  steps.csv.gz   one row per MD step, all segments joined (step = global step, 1-based; t_ps = step * POTIM):
                 target and C position and force (OUTCAR, every step), h = target z - mean z of the top-layer Cu,
                 C-target distance and the FBIAS wall force on the target z (not in OUTCAR's forces), energies,
                 temperature, E-fermi, vacuum levels, dipole, stress, drift, SCF iterations and convergence, timing,
                 max force on free atoms, max drift of the fixed atoms, and every value REPORT prints per step
  frames.npz     all atoms, positions and forces (float32, Angstrom and eV/Angstrom) every <stride> steps plus the
                 last step of every segment; with step, cell, symbols, fixed mask, target/C/top-layer indices
  meta.json      inputs, index_map, run_config/completed/failed/restart json, per-segment step counts (OUTCAR,
                 OSZICAR, REPORT), velocity initialisation, restart-boundary check, VASP version, warnings
  files/         inputs (no POTCAR; its TITEL lines instead), final CONTCAR, run_config etc.; per segment: POSCAR,
                 CONTCAR, INCAR, OSZICAR.gz and REPORT.gz (complete), OUTCAR header and tail, vasp.out/vasp.err
                 head and tail
<out_dir>/summary.csv: one line per window (steps, completeness, SCF, F_z mean, checks).
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
import shutil
import sys
import traceback
from collections import Counter, deque
from multiprocessing import Pool

import numpy as np

NUM = re.compile(rb"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")
KV = re.compile(rb"(\w+)=\s*([-+.\dEeDd]+)")
SMALL = ["run_config.json", "completed.json", "failed.json", "restart.json", "run_script.sh", "index_map.txt",
         "INCAR", "KPOINTS", "ICONST", "POSCAR", "CONTCAR"]


def nums(b):
    return [float(x.replace(b"D", b"E").replace(b"d", b"E")) for x in NUM.findall(b)]


def path(d, name):
    for p in (os.path.join(d, name), os.path.join(d, name + ".gz")):
        if os.path.exists(p):
            return p
    return None


def opn(p):
    return gzip.open(p, "rb") if p.endswith(".gz") else open(p, "rb")


def read_poscar(p):
    L = open(p).read().splitlines()
    cell = float(L[1].split()[0]) * np.array([[float(x) for x in L[i].split()[:3]] for i in (2, 3, 4)])
    species, counts = L[5].split(), [int(x) for x in L[6].split()]
    symbols = [s for s, n in zip(species, counts) for _ in range(n)]
    i = 7 + (L[7].strip()[:1].lower() == "s")
    direct = L[i].strip()[:1].lower() == "d"
    rows = [L[i + 1 + k].split() for k in range(len(symbols))]
    pos = np.array([[float(x) for x in r[:3]] for r in rows])
    pos = pos @ cell if direct else pos
    fixed = np.array([len(r) >= 6 and r[3:6] == ["F", "F", "F"] for r in rows])
    return cell, symbols, pos, fixed


def read_keys(p, sep="="):
    d = {}
    for line in open(p):
        line = line.split("#")[0].split("!")[0]
        if sep == "=" and "=" in line:
            k, v = line.split("=", 1)
            d[k.strip().upper()] = v.strip()
        elif sep == " " and line.split():
            s = line.split()
            d[s[0]] = " ".join(s[1:])
    return d


def parse_oszicar(p):
    rows, n, last = {}, 0, None
    for line in opn(p):
        s = line.split()
        if len(s) > 3 and s[0].endswith(b":"):
            n, last = n + 1, s
        elif len(s) > 2 and s[1] == b"T=":
            r = {"n_scf": n, "dE_last": float(last[3].replace(b"D", b"E")) if last else np.nan}
            r.update({"osz_" + k.decode(): float(v.replace(b"D", b"E")) for k, v in KV.findall(line)})
            rows[int(s[0])] = r
            n, last = 0, None
    return rows


def parse_report(p):
    head, steps, vinit, cur, prev, cnt = [], {}, [], None, [], Counter()
    for line in opn(p):
        s = line.split()
        if len(s) >= 4 and s[0] == b"MD" and s[1] == b"step":
            n = int(s[3])
            cur, cnt = steps.setdefault(n, {}), Counter()
        elif cur is None:
            head.append(line)
        elif s and s[0].endswith(b">"):
            tag, vals, labels = s[0][:-1].decode(), [], []
            for x in s[1:]:
                try:
                    vals.append(float(x.replace(b"D", b"E")))
                except ValueError:
                    labels.append(x.decode())
            hdr = [h.decode() for h in prev] if len(prev) == len(vals) else [str(i) for i in range(len(vals))]
            base = "rep_" + tag + "".join("_" + x for x in labels) + (f"#{cnt[tag]}" if cnt[tag] else "")
            cnt[tag] += 1
            for h, v in zip(hdr, vals):
                cur[base if len(vals) == 1 else f"{base}_{h}"] = v
        elif b"initialized" in line.lower():
            vinit.append(line.strip().decode())
        if s:
            prev = s
    return head, steps, vinit


def parse_outcar(p, N):
    head, tail, boxed, steps, cur, version, in_head = [], deque(maxlen=300), Counter(), [], None, "", True
    f = opn(p)
    for line in f:
        tail.append(line)
        s = line.lstrip()
        if s[:5] == b"-----" and b"Ionic step" in s:
            cur, in_head = {"part_step": int(nums(s)[0]), "n_iter": 0}, False
            continue
        if in_head:                                           # parameters, PAW and setup: everything before step 1
            head.append(line)
            if not version and s.startswith(b"vasp."):
                version = s.strip().decode(errors="replace")
        if s[:5] == b"-----":
            if b"Iteration" in s and cur is not None:
                cur["n_iter"] += 1
            continue
        if s[:1] == b"|":
            boxed[s.strip(b"| \r\n").decode(errors="replace")] += 1
            continue
        if cur is None:
            continue
        try:
            if s.startswith(b"POSITION") and b"TOTAL-FORCE" in s:
                next(f)
                block = [next(f) for _ in range(N)]
                cur["pf"] = np.array(b"".join(block).decode().split(), float).reshape(N, 6)
            elif s.startswith(b"total drift:"):
                cur["drift_x"], cur["drift_y"], cur["drift_z"] = nums(s)[:3]
            elif s.startswith(b"free  energy   TOTEN"):
                cur["TOTEN"] = nums(s)[-1]
            elif s.startswith(b"energy  without entropy"):
                v = nums(s)
                cur["E_wo_S"], cur["E_sigma0"] = v[0], v[-1]
            elif s.startswith(b"kinetic energy EKIN"):
                cur["EKIN"] = nums(s)[-1]
            elif s.startswith(b"kin. lattice"):
                cur["T_outcar"] = nums(s)[-1]
            elif s.startswith(b"total energy   ETOTAL"):
                cur["ETOTAL"] = nums(s)[-1]
            elif s.startswith(b"E-fermi :"):
                cur["E_fermi"] = nums(s.split(b":")[1])[0]
            elif s.startswith(b"vacuum level on the upper"):
                v = nums(s)
                cur["vac_upper"], cur["vac_lower"] = v[-2], v[-1]
            elif s.startswith(b"dipolmoment"):
                cur["dipole_z"] = nums(s)[2]
            elif s.startswith(b"in kB"):
                v = nums(s)
                if len(v) == 6:
                    for k, x in zip(("xx", "yy", "zz", "xy", "yz", "zx"), v):
                        cur["stress_" + k] = x
            elif s.startswith(b"external pressure"):
                cur["p_ext_kB"] = nums(s)[0]
            elif s.startswith(b"maximum distance moved"):
                cur["max_moved"] = nums(s)[-1]
            elif s.startswith(b"LOOP+:"):
                cur["loop_s"] = nums(s)[-1]
                if "pf" in cur and "TOTEN" in cur:
                    steps.append(cur)
                cur = None
        except (StopIteration, ValueError, IndexError):
            cur = None                                        # step cut off (file still being written)
    return dict(steps=steps, head=head, tail=list(tail), boxed=boxed, version=version)


def headtail(src, dst, n=200):
    if src:
        L = list(opn(src))
        with open(dst, "wb") as g:
            g.writelines(L if len(L) <= 2 * n else L[:n] + [b"\n... %d lines skipped ...\n\n" % (len(L) - 2 * n)] + L[-n:])


def copy_gz(src, dst):
    if src:
        with opn(src) as a, gzip.open(dst, "wb") as b:
            shutil.copyfileobj(a, b)


def process(job):
    wdir, odir, stride = job
    os.makedirs(os.path.join(odir, "files"), exist_ok=True)
    inp = os.path.join(wdir, "inputs") if os.path.isdir(os.path.join(wdir, "inputs")) else wdir
    cell, symbols, pos0, fixed = read_poscar(os.path.join(inp, "POSCAR"))
    N, inv = len(symbols), np.linalg.inv(cell)
    im = read_keys(os.path.join(inp, "index_map.txt"), " ")
    incar = read_keys(os.path.join(inp, "INCAR"))
    t = int(im["target_poscar"]) - 1
    c = int(im["C_poscar"]) - 1 if "C_poscar" in im else None
    nelm, ediff = int(float(incar.get("NELM", 60))), float(incar.get("EDIFF", 1e-4))
    potim = float(incar.get("POTIM", 0.5))
    fb = {k: float(incar[k]) for k in ("FBIAS_R0", "FBIAS_A", "FBIAS_D") if k in incar}

    def mic(d):
        fr = d @ inv
        return (fr - np.round(fr)) @ cell

    meta = dict(window=wdir, n_atoms=N, target=t, C=c, nelm=nelm, ediff=ediff, potim_fs=potim, fbias=fb,
                index_map=im, incar=incar, segments=[])
    for name in ("run_config.json", "completed.json", "failed.json", "restart.json"):
        if os.path.exists(os.path.join(wdir, name)):
            meta[name] = json.load(open(os.path.join(wdir, name)))
    for d, tag in ([(inp, "inputs_")] if inp != wdir else []) + [(wdir, "")]:
        for name in SMALL:
            if os.path.exists(os.path.join(d, name)):
                shutil.copy2(os.path.join(d, name), os.path.join(odir, "files", tag + name))
    pot = path(inp, "POTCAR")
    if pot:
        with open(os.path.join(odir, "files", "inputs_POTCAR_TITEL.txt"), "wb") as g:
            g.writelines(l for l in opn(pot) if b"TITEL" in l)

    segs = sorted(d for d in glob.glob(os.path.join(wdir, "part_*")) if os.path.isdir(d))
    if path(wdir, "OUTCAR"):
        segs.append(wdir)
    rows, frames, top, prev_last, gstep = [], [], None, None, 0
    for k, seg in enumerate(segs):
        sname = os.path.basename(seg) if seg != wdir else "current"
        sdir = os.path.join(odir, "files", sname)
        os.makedirs(sdir, exist_ok=True)
        o = parse_outcar(path(seg, "OUTCAR"), N) if path(seg, "OUTCAR") else dict(steps=[], head=[], tail=[],
                                                                                   boxed=Counter(), version="")
        osz = parse_oszicar(path(seg, "OSZICAR")) if path(seg, "OSZICAR") else {}
        rhead, rep, vinit = parse_report(path(seg, "REPORT")) if path(seg, "REPORT") else ([], {}, [])
        info = dict(name=sname, outcar_steps=len(o["steps"]), oszicar_steps=len(osz), report_steps=len(rep),
                    version=o["version"], velocity_init=vinit, warnings=dict(o["boxed"].most_common(60)))
        with open(os.path.join(sdir, "OUTCAR_head.txt"), "wb") as g:
            g.writelines(o["head"])
        with open(os.path.join(sdir, "OUTCAR_tail.txt"), "wb") as g:
            g.writelines(o["tail"])
        for name in ("POSCAR", "CONTCAR", "INCAR", "failed.json", "completed.json", "restart.json"):
            if os.path.exists(os.path.join(seg, name)):
                shutil.copy2(os.path.join(seg, name), os.path.join(sdir, name))
        copy_gz(path(seg, "OSZICAR"), os.path.join(sdir, "OSZICAR.gz"))
        copy_gz(path(seg, "REPORT"), os.path.join(sdir, "REPORT.gz"))
        headtail(path(seg, "vasp.out"), os.path.join(sdir, "vasp.out.headtail"))
        headtail(path(seg, "vasp.err"), os.path.join(sdir, "vasp.err.headtail"))
        st = o["steps"]
        if st and prev_last is not None:
            jump = np.abs(mic(st[0]["pf"][:, :3] - prev_last)).max()
            info["boundary_max_jump_A"] = float(jump)
            if seg == wdir and len(segs) > 1 and len(st) == meta["segments"][-1]["outcar_steps"] and jump < 1e-5:
                info["skipped"] = "same as the previous part"
                meta["segments"].append(info)
                continue
            if jump < 1e-5:
                info["duplicate_first_step_dropped"] = True
                st = st[1:]
        for r in st:
            gstep += 1
            pf = r.pop("pf")
            if top is None:
                cu = [i for i, s in enumerate(symbols) if s == "Cu" and i != t]
                z = pf[cu, 2]
                top = [i for i, zz in zip(cu, z) if zz > np.sort(z)[-8] - 1.0]
                ref = pf[:, :3].copy()
            row = dict(step=gstep, part=k, part_step=r["part_step"], t_ps=gstep * potim / 1000)
            row.update({f"target_{a}": v for a, v in zip(("x", "y", "z", "Fx", "Fy", "Fz"), pf[t])})
            row["h"] = pf[t, 2] - pf[top, 2].mean()
            if c is not None:
                row.update({f"C_{a}": v for a, v in zip(("x", "y", "z", "Fx", "Fy", "Fz"), pf[c])})
                d = mic(pf[t, :3] - pf[c, :3])
                xi = np.linalg.norm(d)
                row["d_CT"] = xi
                if len(fb) == 3:
                    e = np.exp(np.clip(-fb["FBIAS_D"] * (xi / fb["FBIAS_R0"] - 1), -700, 700))
                    row["fbias_Fz_target"] = -fb["FBIAS_A"] * fb["FBIAS_D"] / fb["FBIAS_R0"] * e / (1 + e) ** 2 * d[2] / xi
            free = ~fixed
            free[t] = True
            row["fmax_free"] = np.linalg.norm(pf[free, 3:], axis=1).max()
            row["fixed_maxdisp"] = np.abs(mic(pf[fixed, :3] - ref[fixed])).max() if fixed.any() else 0.0
            row.update(r)
            row.update(osz.get(r["part_step"], {}))
            if "n_scf" in row:
                row["scf_ok"] = int(row["n_scf"] < nelm or abs(row["dE_last"]) < ediff)
            row.update(rep.get(r["part_step"], {}))
            rows.append(row)
            if (gstep - 1) % stride == 0 or r is st[-1]:
                frames.append((gstep, pf))
        if st:
            prev_last = frames[-1][1][:, :3]                  # last step of this segment
        meta["segments"].append(info)

    meta["top_layer"] = top
    json.dump(meta, open(os.path.join(odir, "meta.json"), "w"), indent=1, default=str)
    if not rows:
        return dict(window=os.path.relpath(odir), steps=0, note="no MD steps yet")
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with gzip.open(os.path.join(odir, "steps.csv.gz"), "wt", newline="") as g:
        w = csv.writer(g)
        w.writerow(cols)
        for r in rows:
            w.writerow(["%.10g" % r[k] if isinstance(r.get(k), float) else r.get(k, "") for k in cols])
    np.savez_compressed(os.path.join(odir, "frames.npz"), step=np.array([s for s, _ in frames]),
                        pos=np.array([p[:, :3] for _, p in frames], np.float32),
                        forces=np.array([p[:, 3:] for _, p in frames], np.float32), cell=cell,
                        symbols=np.array(symbols), fixed=fixed, target=t, C=-1 if c is None else c,
                        top_layer=np.array(top))
    a = lambda k: np.array([r.get(k, np.nan) for r in rows], float)
    tps, fz = a("t_ps"), a("target_Fz") + np.nan_to_num(a("fbias_Fz_target"))
    late = tps > 2
    target_steps = meta.get("run_config.json", {}).get("target_steps", "")
    return dict(window=os.path.relpath(odir), segments=len(meta["segments"]), steps=len(rows),
                target_steps=target_steps, time_ps=round(tps[-1], 4),
                complete="completed.json" in meta, failed="failed.json" in meta,
                scf_not_ok=int(np.nansum(1 - a("scf_ok"))), n_scf_mean=round(np.nanmean(a("n_scf")), 2),
                count_mismatch=sum(s["outcar_steps"] != s["oszicar_steps"] or (s["report_steps"] and
                                   s["report_steps"] != s["outcar_steps"]) for s in meta["segments"]),
                velocity_init_parts=sum(bool(s["velocity_init"]) for s in meta["segments"]),
                max_boundary_jump=max([s.get("boundary_max_jump_A", 0) for s in meta["segments"]]),
                h_mean=round(np.mean(a("h")), 4), target_z_range=float(np.ptp(a("target_z"))),
                Fz_mean_after_2ps=round(np.mean(fz[late]), 5) if late.any() else "",
                T_mean=round(np.nanmean(a("T_outcar")), 2), d_CT_max=round(np.nanmax(a("d_CT")), 4) if c is not None else "",
                fixed_maxdisp=float(np.nanmax(a("fixed_maxdisp"))))


def run(job):
    try:
        return process(job)
    except Exception:
        return dict(window=job[1], error=traceback.format_exc().splitlines()[-1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("production_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--stride", type=int, default=10, help="all-atom frames every N steps (default 10 = 5 fs)")
    ap.add_argument("--jobs", type=int, default=4, help="windows processed in parallel")
    ap.add_argument("--only", default="", help="only windows whose path contains this text")
    a = ap.parse_args()
    jobs = []
    for d, sub, files in os.walk(a.production_dir):
        sub[:] = sorted(x for x in sub if not x.startswith("part_") and x != "inputs")
        if (os.path.exists(os.path.join(d, "inputs", "index_map.txt")) or "index_map.txt" in files) and a.only in d:
            jobs.append((d, os.path.join(a.out_dir, os.path.relpath(d, a.production_dir)), a.stride))
    print(f"{len(jobs)} windows")
    os.makedirs(a.out_dir, exist_ok=True)
    out = []
    with Pool(a.jobs) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(r, flush=True)
            out.append(r)
    out.sort(key=lambda r: r["window"])
    cols = list(dict.fromkeys(k for r in out for k in r))
    with open(os.path.join(a.out_dir, "summary.csv"), "w", newline="") as g:
        w = csv.DictWriter(g, cols)
        w.writeheader()
        w.writerows(out)
    size = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(a.out_dir) for f in fs)
    print(f"wrote {a.out_dir}: {size / 1e9:.2f} GB; {sum('error' in r for r in out)} windows with errors")


if __name__ == "__main__":
    sys.exit(main())
