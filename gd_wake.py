"""gd_wake.py - GdfidL wake-potential post-processing (loss / kick factors).

Replaces the original exec()-based notebook. Everything the old cx_list / xsym_list
did by hand is read from each run's run.gdf:
  * bunch length  sigma      <- "define(B_LEN, ...)"
  * source offset x0, y0     <- -lcharge xposition / yposition
  * mirror factor (1/2)      <- dipole run whose low wall in that plane is
                                electric AND lies at 0 (pxlow = 0*...): the image
                                charge doubles the dipole wake, so divide by 2.
  * witness offset           <- read from the scratch file subtitle "(x,y)=(...)"

Conventions (same as the original notebook):
  s > 0 behind the bunch, W in V per As from GdfidL -> x 1e-12 -> V/pC
  loss factor  k_l = -sum(lambda * W_l) ds                [V/pC]
  kick factor  k_t = -sum(lambda * W_x) ds / offset (x f) [V/pC/m]
  quadrupolar: x0y0 run, offset = witness position
  dipolar    : x0.5y0 / x0y0.5 run, witness at 0, offset = source position
Asymmetric structure (as in the original notebook): the wake of the x0y0 run
(driving particle on axis) at witness (0,0) is subtracted from the
quadrupolar and dipolar wakes, removing the kick that exists without offset.
Asymmetry is guessed from the CalcBox (|Xmin| != Xmax) or forced with
asym_x / asym_y. The reference curve is found by its witness position.

Use as a module (import gd_wake, as gd_process.ipynb does) or from the
command line:  python gd_wake.py ROOT [-o OUTDIR] [--plot]   (see README.md)
"""
from __future__ import annotations
import re, glob, os
from dataclasses import dataclass, field
import numpy as np

_num = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


@dataclass
class Curve:
    s: np.ndarray            # [m]
    w: np.ndarray            # [V/As] as written by GdfidL
    xy: tuple                # witness (x, y) [m] from the subtitle
    comment: str = ""
    charge: np.ndarray | None = None   # (s, rho) if present (Wq files)

    @property
    def gdfidl_zloss(self):
        m = re.search(r"\[xyz\]loss=\s*\(([^)]*)\)", self.comment)
        if not m:
            return None
        return [float(v.replace("e", "e")) for v in _num.findall(m.group(1))]


def read_curve(path) -> Curve:
    s, w, cs, cw = [], [], [], []
    xy, comment, mode = (0.0, 0.0), "", None
    for line in open(path, errors="replace"):
        t = line.strip()
        if t.startswith("% subtitle"):
            m = re.search(r"\(x,y\)\s*=\s*\(([^)]*)\)", t)
            if m:
                v = [float(x) for x in _num.findall(m.group(1))]
                xy = (v[0], v[1])
        elif t.startswith("% comment"):
            comment = t
        elif "BEGIN_DATA" in t or "start of data" in t:
            mode = "data"
        elif "BEGIN_CHARGE" in t:
            mode = "charge"
        elif "END_CHARGE" in t or "END_DATA" in t:
            mode = None
        elif t and t[0] not in "#%$" and mode:
            a, b = t.split()[:2]
            (s if mode == "data" else cs).append(float(a))
            (w if mode == "data" else cw).append(float(b))
    ch = (np.array(cs), np.array(cw)) if cs else None
    return Curve(np.array(s), np.array(w), xy, comment, ch)


@dataclass
class RunInfo:
    path: str
    sigma: float
    x0: float
    y0: float
    bc: dict = field(default_factory=dict)       # cxlow, cxhigh, cylow, ...
    pxlow_factor: float = 1.0
    pylow_factor: float = 1.0
    kappa: float | None = None                    # S/m if a lossy background is set
    box: dict = field(default_factory=dict)       # SS2GD_CalcBox{X,Y}{min,max} [m]

    @property
    def box_sym_x(self):
        b = self.box
        return not b or abs(b.get("Xmin", 0) + b.get("Xmax", 0)) < 1e-9

    @property
    def box_sym_y(self):
        b = self.box
        return not b or abs(b.get("Ymin", 0) + b.get("Ymax", 0)) < 1e-9

    @property
    def symplane_x(self):   # model cut at x = 0 (symmetry assumed by the run)
        return self.pxlow_factor == 0

    @property
    def symplane_y(self):
        return self.pylow_factor == 0

    @property
    def mirror_x(self):   # electric wall on the symmetry plane x = 0
        return self.bc.get("cxlow") == "electric" and self.pxlow_factor == 0

    @property
    def mirror_y(self):
        return self.bc.get("cylow") == "electric" and self.pylow_factor == 0


def read_run(run_dir) -> RunInfo:
    txt = re.sub(r"#.*", "", open(os.path.join(run_dir, "run.gdf")).read())
    defs = dict(re.findall(r"define\(\s*(\w+)\s*,\s*([^)]*?)\s*\)", txt))
    def val(v):
        v = v.strip()
        return float(defs.get(v, v))
    sigma = val(re.search(r"sigma\s*=\s*([\w.+-]+)", txt).group(1))
    x0 = val(re.search(r"xposition\s*=\s*([\w.+-]+)", txt).group(1))
    y0 = val(re.search(r"yposition\s*=\s*([\w.+-]+)", txt).group(1))
    bc = dict(re.findall(r"(c[xyz](?:low|high))\s*=\s*(\w+)", txt))
    px = re.search(r"pxlow\s*=\s*([\d.]+)\s*\*", txt)
    py = re.search(r"pylow\s*=\s*([\d.]+)\s*\*", txt)
    kap = re.search(r"kappa\s*=\s*([\d.eE+-]+)", txt)
    box = {}
    for p in glob.glob(os.path.join(run_dir, "cst_files", "parameters.inc")):
        for k, v in re.findall(r"SS2GD_CalcBox([XY](?:min|max))\s*,\s*([-+\d.eE]+)", open(p).read()):
            box[k] = float(v)
    return RunInfo(run_dir, sigma, x0, y0, bc,
                   float(px.group(1)) if px else 1.0,
                   float(py.group(1)) if py else 1.0,
                   float(kap.group(1)) if kap else None, box)


def find_curve(run_dir, comp, xy, tol=1e-9):
    """scratch.<comp>*_AT_XY.* whose subtitle witness (x,y) equals xy."""
    for f in sorted(glob.glob(os.path.join(run_dir, f"scratch.{comp}*_AT_XY.*"))):
        cur = read_curve(f)
        if abs(cur.xy[0] - xy[0]) < tol and abs(cur.xy[1] - xy[1]) < tol:
            return cur
    return None


def gauss(s, sigma):
    return np.exp(-s**2 / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))


def lengthen(s, w, sigma_sim, sigma_new):
    """Wake potential of a longer Gaussian bunch: convolve with a Gaussian of
    width sqrt(sigma_new^2 - sigma_sim^2) (exact for Gaussian bunches)."""
    if sigma_new is None or np.isclose(sigma_new, sigma_sim):
        return w
    if sigma_new < sigma_sim:
        raise ValueError("cannot shorten the bunch below the simulated sigma")
    ds = s[1] - s[0]
    sg = np.sqrt(sigma_new**2 - sigma_sim**2)
    k = np.arange(-int(6 * sg / ds), int(6 * sg / ds) + 1) * ds
    g = gauss(k, sg) * ds
    return np.convolve(w, g, mode="same")


def integrate(s, w, sigma):
    ds = s[1] - s[0]
    return -np.sum(gauss(s, sigma) * w) * ds


def analyse(run_dir, kind, sigma_eval=None, asym=None, ref_dir=None):
    """kind: 'z' | 'Qx' | 'Qy' | 'Dx' | 'Dy'.
    asym : True/False = structure (not) symmetric in the plane of `kind`;
           None = guess from the CalcBox in cst_files/parameters.inc.
    ref_dir: run with the driving particle on axis (x0y0 folder) whose
           wake at witness (0,0) is subtracted when asym is True
           (same as the original notebook's wakex_ref / wakey_ref).
    Returns dict with s [m], wake in V/pC (z) or V/pC/m (transverse), factor."""
    info = read_run(run_dir)
    fname = {"z": "Wq", "Qx": "WX", "Qy": "WY", "Dx": "WX", "Dy": "WY"}[kind]
    cur = read_curve(sorted(glob.glob(os.path.join(run_dir, f"scratch.{fname}_AT_XY.0001")))[0])
    plane = kind[-1] if kind != "z" else None
    if asym is None and plane:
        asym = not (info.box_sym_x if plane == "x" else info.box_sym_y)
    ref_used = None
    if asym and plane:
        if (info.symplane_x if plane == "x" else info.symplane_y):
            raise ValueError(f"{run_dir}: structure treated as asymmetric in {plane}, "
                             f"but the run cuts the model at {plane} = 0 (p{plane}low = 0*...)")
        rdir = ref_dir or run_dir
        ref = find_curve(rdir, fname, (0.0, 0.0))
        if ref is None:
            raise FileNotFoundError(f"asymmetric in {plane}: no scratch.{fname}*_AT_XY.* at witness "
                                    f"(0,0) in {rdir}; add w{plane}atxy=(0.,0.) to its post-processing")
        if len(ref.s) != len(cur.s) or not np.allclose(ref.s, cur.s):
            ref_w = np.interp(cur.s, ref.s, ref.w, left=0.0, right=0.0)
        else:
            ref_w = ref.w
        cur = Curve(cur.s, cur.w - ref_w, cur.xy, cur.comment, cur.charge)
        ref_used = rdir
    sig = sigma_eval or info.sigma
    w = lengthen(cur.s, cur.w, info.sigma, sig) * 1e-12          # V/pC
    norm, mirror = 1.0, 1.0
    if kind == "Qx": norm = cur.xy[0]
    if kind == "Qy": norm = cur.xy[1]
    if kind in ("Dx", "Dy") and (cur.xy != (0.0, 0.0)) and not asym:
        import warnings
        warnings.warn(f"{run_dir}: dipolar witness at {cur.xy}, not (0,0); "
                      "the result contains a quadrupolar part")
    if kind == "Dx": norm, mirror = info.x0, (0.5 if info.mirror_x else 1.0)
    if kind == "Dy": norm, mirror = info.y0, (0.5 if info.mirror_y else 1.0)
    w = w * mirror / norm
    return dict(s=cur.s, w=w, factor=integrate(cur.s, w, sig), sigma=sig,
                sigma_sim=info.sigma, mirror=mirror, offset=norm,
                witness=cur.xy, kappa=info.kappa, gdfidl=cur.gdfidl_zloss,
                asym=bool(asym), ref=ref_used)


FOLDERS = {"z": "x0y0", "Qx": "x0y0", "Qy": "x0y0", "Dx": "x0.5y0", "Dy": "x0y0.5"}


def analyse_geometry(geom_dir, cu=False, sigma_eval=None, asym_x=None, asym_y=None):
    """asym_x / asym_y: None = guess from the CalcBox; True/False to force."""
    sfx = "_Cu" if cu else ""
    ref_dir = os.path.join(geom_dir, FOLDERS["z"] + sfx)       # driving particle on axis
    out = {}
    for kind, sub in FOLDERS.items():
        asym = None if kind == "z" else (asym_x if kind.endswith("x") else asym_y)
        out[kind] = analyse(os.path.join(geom_dir, sub + sfx), kind, sigma_eval, asym, ref_dir)
    return out


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
KINDS = ["z", "Qx", "Qy", "Dx", "Dy"]
UNITS = {"z": "V/pC", "Qx": "V/pC/m", "Qy": "V/pC/m", "Dx": "V/pC/m", "Dy": "V/pC/m"}


def _find_geometries(root):
    """Sub-folders of root that hold an on-axis run folder (x0y0 by default)."""
    return sorted(d for d in os.listdir(root)
                  if os.path.isdir(os.path.join(root, d, FOLDERS["z"])))


def run_conditions(root, geometries, walls, cu_suffix="_Cu"):
    """One row per run folder: what was read from run.gdf (for checking)."""
    rows = []
    for g in geometries:
        for w in walls:
            sfx = cu_suffix if w != "PEC" else ""
            for sub in dict.fromkeys(FOLDERS.values()):
                d = os.path.join(root, g, sub + sfx)
                r = read_run(d)
                rows.append(dict(geometry=g, wall=w, folder=sub + sfx,
                                 sigma_mm=r.sigma * 1e3, x0_mm=r.x0 * 1e3, y0_mm=r.y0 * 1e3,
                                 cxlow=r.bc.get("cxlow"), cylow=r.bc.get("cylow"),
                                 halve_Dx=r.mirror_x, halve_Dy=r.mirror_y, kappa=r.kappa,
                                 box_sym_x=r.box_sym_x, box_sym_y=r.box_sym_y))
    return rows


def compare(root, geometries, walls, reference=None, asym=None, cu_suffix="_Cu"):
    """Loss / kick factors of every geometry and wall.
    asym: {geometry: (asym_x, asym_y)}, each None (guess), True or False.
    Returns (rows, wakes) with wakes[(geometry, wall)] = analyse_geometry(...)."""
    asym = asym or {}
    rows, wakes = [], {}
    for g in geometries:
        ax, ay = asym.get(g, (None, None))
        for w in walls:
            cu = w != "PEC"
            if cu and cu_suffix != "_Cu":
                raise ValueError("analyse_geometry expects the _Cu suffix")
            r = analyse_geometry(os.path.join(root, g), cu, None, ax, ay)
            wakes[(g, w)] = r
            row = dict(geometry=g, wall=w, sigma_z_mm=round(r["z"]["sigma"] * 1e3, 3))
            row.update({f"k_{k}": r[k]["factor"] for k in KINDS})
            gz = r["z"]["gdfidl"]
            row["k_z_gdfidl"] = -gz[2] * 1e-12 if gz else float("nan")
            row["ref_subtracted_x"] = r["Dx"]["asym"]
            row["ref_subtracted_y"] = r["Dy"]["asym"]
            rows.append(row)
    if reference:
        base = {(r["wall"]): r for r in rows if r["geometry"] == reference}
        for r in rows:
            b = base.get(r["wall"])
            for k in KINDS:
                r[f"k_{k}_vs_{reference}_%"] = (100 * (r[f"k_{k}"] / b[f"k_{k}"] - 1)
                                                if b else float("nan"))
    return rows, wakes


def _write_csv(path, rows):
    import csv
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def _print_table(rows, reference):
    head = ["geometry", "wall"] + [f"k_{k}" for k in KINDS]
    print("  ".join(f"{h:>14}" for h in head))
    for r in rows:
        cells = [f"{r['geometry']:>14}", f"{r['wall']:>14}"]
        for k in KINDS:
            v = f"{r[f'k_{k}']:.4g}"
            p = r.get(f"k_{k}_vs_{reference}_%") if reference else None
            if p is not None and r["geometry"] != reference and p == p:
                v += f" ({p:+.1f}%)"
            cells.append(f"{v:>14}")
        print("  ".join(cells))
    print("units: k_z V/pC, others V/pC/m;  k = -sum(lambda W ds)")


def _plot(wakes, geometries, walls, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    label = {"z": "W_z [V/pC]", "Qx": "W_x,Q [V/pC/m]", "Qy": "W_y,Q [V/pC/m]",
             "Dx": "W_x,D [V/pC/m]", "Dy": "W_y,D [V/pC/m]"}
    for w in walls:
        fig, axs = plt.subplots(len(KINDS), 1, figsize=(8, 2.2 * len(KINDS)), sharex=True)
        for ax, k in zip(axs, KINDS):
            for g in geometries:
                r = wakes[(g, w)][k]
                ax.plot(r["s"] * 1e3, r["w"], label=f"{g}: k = {r['factor']:.3g}")
            s = r["s"]
            ymax = np.abs(ax.get_ylim()).max()
            ax.plot(s * 1e3, gauss(s, r["sigma"]) / gauss(0, r["sigma"]) * 0.5 * ymax, ":",
                    c="grey", label="bunch (scaled)")
            ax.axhline(0, c="lightgrey", lw=0.6)
            ax.set_ylabel(label[k])
            ax.legend(fontsize=8, frameon=False)
        axs[-1].set_xlabel("s [mm]")
        axs[0].set_title(f"{w}, sigma_z = {r['sigma'] * 1e3:.2f} mm")
        fig.tight_layout()
        p = os.path.join(outdir, f"wakes_{w}.png")
        fig.savefig(p, dpi=200)
        plt.close(fig)
        print("wrote", p)


def main(argv=None):
    import argparse, sys
    ap = argparse.ArgumentParser(
        prog="gd_wake.py",
        description="Loss / kick factors and wakes from GdfidL runs "
                    "(ROOT/<geometry>/{x0y0,x0.5y0,x0y0.5}[_Cu]/scratch.*)")
    ap.add_argument("root", help="folder holding one sub-folder per geometry")
    ap.add_argument("-g", "--geometries", nargs="+",
                    help="geometries to compare (default: every sub-folder with x0y0)")
    ap.add_argument("-w", "--walls", nargs="+", choices=["PEC", "Cu"],
                    help="wall cases (default: PEC, plus Cu if the _Cu folders exist)")
    ap.add_argument("-r", "--reference", help="geometry for the %% change column "
                    "(default: 'baseline' if present, else the first geometry)")
    ap.add_argument("-o", "--outdir", default=".", help="where CSV / PNG files go (default: .)")
    ap.add_argument("--asym-x", nargs="*", default=[], metavar="GEOM",
                    help="force: asymmetric in x (subtract the on-axis reference wake)")
    ap.add_argument("--asym-y", nargs="*", default=[], metavar="GEOM",
                    help="force: asymmetric in y")
    ap.add_argument("--sym-x", nargs="*", default=[], metavar="GEOM", help="force: symmetric in x")
    ap.add_argument("--sym-y", nargs="*", default=[], metavar="GEOM", help="force: symmetric in y")
    ap.add_argument("--check", action="store_true",
                    help="only print what was read from each run.gdf, then stop")
    ap.add_argument("--plot", action="store_true", help="also save wakes_<wall>.png")
    ap.add_argument("--no-wake-csv", action="store_true", help="do not write wake_<geom>_<wall>.csv")
    a = ap.parse_args(argv)

    geoms = a.geometries or _find_geometries(a.root)
    if not geoms:
        ap.error(f"no geometry folders with '{FOLDERS['z']}' under {a.root}")
    walls = a.walls or (["PEC"] + (["Cu"] if all(
        os.path.isdir(os.path.join(a.root, g, FOLDERS["z"] + "_Cu")) for g in geoms) else []))
    ref = a.reference or ("baseline" if "baseline" in geoms else geoms[0])

    def flag(g, yes, no):
        return True if g in yes else (False if g in no else None)
    asym = {g: (flag(g, a.asym_x, a.sym_x), flag(g, a.asym_y, a.sym_y)) for g in geoms}

    print(f"root: {a.root}\ngeometries: {', '.join(geoms)}\nwalls: {', '.join(walls)}"
          f"\nreference: {ref}\n")
    try:
        cond = run_conditions(a.root, geoms, walls)
    except (OSError, AttributeError) as e:
        print(f"error reading run.gdf: {e}", file=sys.stderr)
        return 1
    print("run conditions read from run.gdf:")
    for c in cond:
        print(f"  {c['geometry']:>14} {c['folder']:<10} sigma={c['sigma_mm']:.3g} mm  "
              f"src=({c['x0_mm']:.3g},{c['y0_mm']:.3g}) mm  cxlow={c['cxlow']} cylow={c['cylow']}  "
              f"halve(Dx,Dy)=({c['halve_Dx']},{c['halve_Dy']})  kappa={c['kappa']}  "
              f"box_sym(x,y)=({c['box_sym_x']},{c['box_sym_y']})")
    print()
    if a.check:
        return 0

    try:
        rows, wakes = compare(a.root, geoms, walls, ref, asym)
    except (ValueError, FileNotFoundError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    _print_table(rows, ref)
    os.makedirs(a.outdir, exist_ok=True)
    p = os.path.join(a.outdir, "loss_kick_factors.csv")
    _write_csv(p, rows)
    print("\nwrote", p)
    if not a.no_wake_csv:
        for (g, w), r in wakes.items():
            s = r["z"]["s"]
            cols = {"s_m": s}
            for k in KINDS:
                cols[f"W{k}_{UNITS[k].replace('/', '_per_')}"] = np.interp(s, r[k]["s"], r[k]["w"])
            p = os.path.join(a.outdir, f"wake_{g}_{w}.csv")
            np.savetxt(p, np.column_stack(list(cols.values())), delimiter=",",
                       header=",".join(cols), comments="", fmt="%.6e")
            print("wrote", p)
    if a.plot:
        _plot(wakes, geoms, walls, a.outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
