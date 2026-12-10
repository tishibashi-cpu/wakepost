"""GdfidL reader for wakepost.

Expected layout:  ROOT/<geometry>/{x0y0, x0.5y0, x0y0.5}[_Cu]/
  run.gdf, scratch.{Wq,WX,WY}_AT_XY.*, cst_files/parameters.inc

Read from each run.gdf (nothing to set by hand):
  * bunch length sigma   <- -lcharge sigma (define(B_LEN, ...) resolved)
  * source offset x0, y0 <- -lcharge xposition / yposition
  * factor 1/2           <- dipolar run cut at the symmetry plane (pxlow = 0*...)
                            with an electric wall there: the image charge
                            doubles the dipolar wake
  * kappa                <- conductivity of a lossy background (resistive wall)
Read from the scratch files: the data rows (BEGIN_DATA .. BEGIN_CHARGE/END_DATA)
and the witness position in the subtitle "(x,y)=(...)".

Quadrupolar: x0y0 run, divided by the witness offset.
Dipolar    : x0.5y0 / x0y0.5 run, witness at (0,0), divided by the source offset.
Asymmetric structure (as in the original notebook): the x0y0 wake at witness
(0,0) is subtracted from the quadrupolar and dipolar wakes. Asymmetry is guessed
from the CalcBox (|Xmin| != Xmax) or forced with asym_x / asym_y; the reference
curve is found by its witness position, not by its file number.
"""
from __future__ import annotations
import glob
import os
import re
import warnings
from dataclasses import dataclass, field

import numpy as np

from .factors import (KINDS, Curve, add_percent, gauss, subtract_reference,  # noqa: F401
                      wake_and_factor)

FOLDERS = {"z": "x0y0", "Qx": "x0y0", "Qy": "x0y0", "Dx": "x0.5y0", "Dy": "x0y0.5"}
FILES = {"z": "Wq", "Qx": "WX", "Qy": "WY", "Dx": "WX", "Dy": "WY"}
CU_SUFFIX = "_Cu"

_num = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


# --- scratch files ------------------------------------------------------------

def read_curve(path) -> Curve:
    """A GdfidL scratch.*_AT_XY.* file: data rows, witness (x, y), header comment
    and, in Wq files, the line-charge block."""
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


def gdfidl_loss(cur: Curve):
    """[xloss, yloss, zloss] in V/As from the header comment, or None."""
    m = re.search(r"\[xyz\]loss=\s*\(([^)]*)\)", cur.comment)
    return [float(v) for v in _num.findall(m.group(1))] if m else None


def find_curve(run_dir, comp, xy, tol=1e-9):
    """scratch.<comp>*_AT_XY.* whose witness (x,y) equals xy, or None."""
    for f in sorted(glob.glob(os.path.join(run_dir, f"scratch.{comp}*_AT_XY.*"))):
        cur = read_curve(f)
        if abs(cur.xy[0] - xy[0]) < tol and abs(cur.xy[1] - xy[1]) < tol:
            return cur
    return None


# --- run.gdf ------------------------------------------------------------------

@dataclass
class RunInfo:
    path: str
    sigma: float
    x0: float
    y0: float
    bc: dict = field(default_factory=dict)       # cxlow, cxhigh, cylow, ...
    pxlow_factor: float = 1.0
    pylow_factor: float = 1.0
    kappa: float | None = None                    # S/m of a lossy background
    box: dict = field(default_factory=dict)       # SS2GD_CalcBox{X,Y}{min,max} [m]

    @property
    def box_sym_x(self):
        return not self.box or abs(self.box.get("Xmin", 0) + self.box.get("Xmax", 0)) < 1e-9

    @property
    def box_sym_y(self):
        return not self.box or abs(self.box.get("Ymin", 0) + self.box.get("Ymax", 0)) < 1e-9

    @property
    def symplane_x(self):      # model cut at x = 0
        return self.pxlow_factor == 0

    @property
    def symplane_y(self):
        return self.pylow_factor == 0

    @property
    def mirror_x(self):        # electric wall on the plane x = 0
        return self.bc.get("cxlow") == "electric" and self.symplane_x

    @property
    def mirror_y(self):
        return self.bc.get("cylow") == "electric" and self.symplane_y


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


# --- one wake, one geometry ---------------------------------------------------

def analyse(run_dir, kind, sigma_eval=None, asym=None, ref_dir=None):
    """kind: 'z' | 'Qx' | 'Qy' | 'Dx' | 'Dy'.
    asym : True/False = structure (not) symmetric in the plane of `kind`;
           None = guess from the CalcBox.
    ref_dir: on-axis run (x0y0) whose wake at witness (0,0) is subtracted
           when asym is True.
    Returns dict with s [m], w [V/pC or V/pC/m], factor, and what was used."""
    info = read_run(run_dir)
    fname = FILES[kind]
    files = sorted(glob.glob(os.path.join(run_dir, f"scratch.{fname}_AT_XY.0001")))
    if not files:
        raise FileNotFoundError(f"{run_dir}: no scratch.{fname}_AT_XY.0001")
    cur = read_curve(files[0])
    plane = kind[-1] if kind != "z" else None
    if asym is None and plane:
        asym = not (info.box_sym_x if plane == "x" else info.box_sym_y)
    ref_used = None
    if asym and plane:
        if info.symplane_x if plane == "x" else info.symplane_y:
            raise ValueError(f"{run_dir}: structure treated as asymmetric in {plane}, "
                             f"but the run cuts the model at {plane} = 0 (p{plane}low = 0*...)")
        rdir = ref_dir or run_dir
        ref = find_curve(rdir, fname, (0.0, 0.0))
        if ref is None:
            raise FileNotFoundError(f"asymmetric in {plane}: no scratch.{fname}*_AT_XY.* at witness "
                                    f"(0,0) in {rdir}; add w{plane}atxy=(0.,0.) to its post-processing")
        cur = subtract_reference(cur, ref)
        ref_used = rdir

    offset, mirror = 1.0, 1.0
    if kind == "Qx":
        offset = cur.xy[0]
    elif kind == "Qy":
        offset = cur.xy[1]
    elif kind in ("Dx", "Dy"):
        if cur.xy != (0.0, 0.0) and not asym:
            warnings.warn(f"{run_dir}: dipolar witness at {cur.xy}, not (0,0); "
                          "the result contains a quadrupolar part")
        offset = info.x0 if kind == "Dx" else info.y0
        mirror = 0.5 if (info.mirror_x if kind == "Dx" else info.mirror_y) else 1.0

    out = wake_and_factor(cur, info.sigma, offset, mirror, sigma_eval)
    out.update(kappa=info.kappa, gdfidl=gdfidl_loss(cur), asym=bool(asym), ref=ref_used)
    return out


def analyse_geometry(geom_dir, cu=False, sigma_eval=None, asym_x=None, asym_y=None):
    """All five wakes of one geometry. asym_x / asym_y: None = guess, True/False = force."""
    sfx = CU_SUFFIX if cu else ""
    ref_dir = os.path.join(geom_dir, FOLDERS["z"] + sfx)
    out = {}
    for kind, sub in FOLDERS.items():
        asym = None if kind == "z" else (asym_x if kind.endswith("x") else asym_y)
        out[kind] = analyse(os.path.join(geom_dir, sub + sfx), kind, sigma_eval, asym, ref_dir)
    return out


# --- several geometries -------------------------------------------------------

def find_geometries(root):
    """Sub-folders of root that hold an on-axis run folder."""
    return sorted(d for d in os.listdir(root) if os.path.isdir(os.path.join(root, d, FOLDERS["z"])))


def default_walls(root, geometries):
    has_cu = all(os.path.isdir(os.path.join(root, g, FOLDERS["z"] + CU_SUFFIX)) for g in geometries)
    return ["PEC"] + (["Cu"] if has_cu else [])


def run_conditions(root, geometries, walls):
    """One row per run folder with what was read from run.gdf (for checking)."""
    rows = []
    for g in geometries:
        for w in walls:
            sfx = CU_SUFFIX if w != "PEC" else ""
            for sub in dict.fromkeys(FOLDERS.values()):
                r = read_run(os.path.join(root, g, sub + sfx))
                rows.append(dict(geometry=g, wall=w, folder=sub + sfx,
                                 sigma_mm=r.sigma * 1e3, x0_mm=r.x0 * 1e3, y0_mm=r.y0 * 1e3,
                                 cxlow=r.bc.get("cxlow"), cylow=r.bc.get("cylow"),
                                 halve_Dx=r.mirror_x, halve_Dy=r.mirror_y, kappa=r.kappa,
                                 box_sym_x=r.box_sym_x, box_sym_y=r.box_sym_y))
    return rows


def compare(root, geometries, walls, reference=None, asym=None):
    """Loss / kick factors of every geometry and wall.
    asym: {geometry: (asym_x, asym_y)}, each None (guess), True or False.
    Returns (rows, wakes) with wakes[(geometry, wall)] = analyse_geometry(...)."""
    asym = asym or {}
    rows, wakes = [], {}
    for g in geometries:
        ax, ay = asym.get(g, (None, None))
        for w in walls:
            r = analyse_geometry(os.path.join(root, g), w != "PEC", None, ax, ay)
            wakes[(g, w)] = r
            row = dict(geometry=g, wall=w, sigma_z_mm=round(r["z"]["sigma"] * 1e3, 3))
            row.update({f"k_{k}": r[k]["factor"] for k in KINDS})
            gz = r["z"]["gdfidl"]
            row["k_z_gdfidl"] = -gz[2] * 1e-12 if gz else float("nan")
            row["ref_subtracted_x"] = r["Dx"]["asym"]
            row["ref_subtracted_y"] = r["Dy"]["asym"]
            rows.append(row)
    if reference:
        add_percent(rows, reference)
    return rows, wakes
