"""ECHO3D reader for wakepost.

Two kinds of case folder are understood.

1. Raw ECHO3D output (preferred). A case folder holds one or more run folders,
   each with Results/input.txt and Results/wake3Dindirect.bin (a run folder may
   also be given directly). Everything is read from input.txt: sigma_z
   (BunchSigma), mesh steps (Steps), beam position (BunchPosition, dY, dZ) and
   the boundary conditions. The wakes are computed as ECHO's own Python
   post-processing does (PP_CreateTransverseWake, PP_LongitudinalWake,
   PP_TransQuadWake, PP_TransDipoleWakeY).

   Axes: ECHO3D's beam runs along its x axis. wakepost uses the convention of
   the other codes: ECHO (x, y, z) -> wakepost (z, y, x), i.e. ECHO y is the
   vertical direction and ECHO z the horizontal one.

   The role of each run is taken from its boundary conditions, not its name:
   * beam on an electric plane at the edge of the domain -> no field (skipped);
   * beam offset from an electric plane at the edge (symmetric model cut on
     that plane) -> dipolar wake of that plane, single run, as in
     PP_TransDipoleWakeY with mydir0 = '-';
   * beam on magnetic planes and/or inside the domain -> longitudinal and
     quadrupolar wakes ("axis run");
   * full model (no symmetry plane through the beam): the dipolar wake is the
     difference between an offset run and the axis run, divided by the offset,
     as in PP_TransDipoleWakeY with mydir0 = the axis run. Which run is the
     axis run is decided as the one whose beam is closest to (y, z) = (0, 0)
     in the geometry, unless given with axis_run.
   A component that no run provides is returned as not available.

2. Wakes already post-processed and renamed (legacy): CASE/wake/wake{z,Dx,Dy,
   Qx,Qy}.txt, s in cm, W in V/pC or V/pC/m. sigma_z is read from an input.txt
   in the case folder (or its Results/) when there is one.

Sign: k = -sum(lambda W ds) as everywhere in wakepost; the transverse wakes are
multiplied by -1 (ECHO's scripts use LongLoss3d(-W) for kicks), the
longitudinal wake is used as is.
"""
from __future__ import annotations
import ast
import glob
import os
import re

import numpy as np

from .factors import KINDS, fill_nan, make_result

SIGN = {"z": 1.0, "Dx": -1.0, "Dy": -1.0, "Qx": -1.0, "Qy": -1.0}
CODE_FILES = {"z": "loss_factor", "Dx": "kick_factorDx", "Dy": "kick_factorDy",
              "Qx": "kick_factorQx", "Qy": "kick_factorQy"}
UNIT = {"m": 1.0, "cm": 1e-2, "mm": 1e-3}
# ECHO transverse axis -> wakepost component suffix
ECHO_TO_WP = {"y": "y", "z": "x"}


# --- input.txt ----------------------------------------------------------------

def read_input(path):
    """ECHO3D input.txt as a dict (MATLAB-style lists become Python lists)."""
    out = {}
    for line in open(path, errors="replace"):
        line = line.split("%")[0].strip()
        m = re.match(r"(\w+)\s*=\s*(.*)", line)
        if not m:
            continue
        k, v = m.group(1), m.group(2).strip()
        if v.startswith("["):
            v = re.sub(r"\s+", ",", v.strip("[] ").strip())
            v = "[" + v + "]"
        try:
            out[k] = ast.literal_eval(v)
        except (ValueError, SyntaxError):
            out[k] = v.strip("'\"")
    return out


def _find_input(folder):
    for p in (os.path.join(folder, "Results", "input.txt"), os.path.join(folder, "input.txt")):
        if os.path.isfile(p):
            return p
    return None


class Run:
    """One ECHO3D run: input.txt + Results/wake3Dindirect.bin."""

    def __init__(self, folder):
        self.folder = folder
        self.name = os.path.basename(os.path.normpath(folder))
        p = _find_input(folder)
        if p is None:
            raise FileNotFoundError(f"{folder}: no input.txt")
        self.inp = inp = read_input(p)
        u = UNIT.get(str(inp.get("Units", "mm")).strip("'\" "), None)
        if u is None:
            raise ValueError(f"{p}: unknown Units {inp.get('Units')}")
        self.unit = u
        self.sigma = float(inp["BunchSigma"]) * u                     # m
        self.hx, self.hy, self.hz = (float(h) * u for h in inp["Steps"])
        self.ny0, self.nz0 = (int(v) for v in inp.get("BunchPosition", [0, 0]))
        self.ymin, self.ymax = (float(v) * u for v in inp.get("dY", [0, 0]))
        self.zmin, self.zmax = (float(v) * u for v in inp.get("dZ", [0, 0]))
        self.bcy = [int(v) for v in inp.get("BoundaryConditionsY", [1, 1])]
        self.bcz = [int(v) for v in inp.get("BoundaryConditionsZ", [1, 1])]
        self.y0 = self.ymin + self.ny0 * self.hy                       # beam position [m]
        self.z0 = self.zmin + self.nz0 * self.hz
        self._W = None

    # 0 magnetic, 1 electric, 2 PML (ECHO3D manual)
    def on_electric(self, plane):
        n, bc = (self.ny0, self.bcy[0]) if plane == "y" else (self.nz0, self.bcz[0])
        return n == 0 and bc == 1

    MIRROR_FRACTION = 0.05

    def mirror_offset(self, plane):
        """Beam offset, in mesh lines, from an electric edge plane that is taken
        as a symmetry plane (beam within 5 % of the domain size from it);
        0 otherwise (e.g. a full model whose outer wall is electric)."""
        if plane == "y":
            n, bc, h, ext = self.ny0, self.bcy[0], self.hy, self.ymax - self.ymin
        else:
            n, bc, h, ext = self.nz0, self.bcz[0], self.hz, self.zmax - self.zmin
        near = ext > 0 and n * h <= self.MIRROR_FRACTION * ext
        return n if (n > 0 and bc == 1 and near) else 0

    def on_magnetic(self, plane):
        n, bc = (self.ny0, self.bcy[0]) if plane == "y" else (self.nz0, self.bcz[0])
        return n == 0 and bc == 0

    @property
    def W(self):
        """Longitudinal wake W[iz, iy, ix] [V/pC] on the monitor grid around the beam."""
        if self._W is None:
            p = os.path.join(self.folder, "Results", "wake3Dindirect.bin")
            with open(p, "rb") as f:
                nx, ny, nz = (int(v) for v in np.fromfile(f, np.int32, 3))
                np.fromfile(f, np.float64, ny)                          # y grid (cm)
                np.fromfile(f, np.float64, nz)                          # z grid (cm)
                v = np.fromfile(f, np.float64, nx * ny * nz)
            if v.size != nx * ny * nz:
                raise ValueError(f"{p}: file too short")
            # ECHO order: index = ix*ny*nz + iy*nz + iz
            self._W = v.reshape(nx, ny, nz).transpose(2, 1, 0).copy()
        return self._W

    @property
    def s(self):
        nx = self.W.shape[2]
        return -5 * self.sigma + self.hx * np.arange(1, nx + 1)          # m

    def _integrated(self):
        h = self.hx / self.unit                                         # ECHO scripts work in Units
        W = self.W
        WI = np.zeros_like(W)
        WI[:, :, 1:] = np.cumsum(0.5 * (W[:, :, 1:] + W[:, :, :-1]), axis=2) * h
        return WI

    def transverse(self):
        """(Wy, Wz) as PP_CreateTransverseWake: -d/dy and -d/dz of the integrated
        wake at mid-points, in V/pC (offsets in Units)."""
        WI = self._integrated()
        hy, hz = self.hy / self.unit, self.hz / self.unit
        Wy = (WI[:, :-1, :] - WI[:, 1:, :]) / hy
        Wz = (WI[:-1, :, :] - WI[1:, :, :]) / hz
        return Wy, Wz

    def idx(self):
        """Beam indices in the monitor grid (0-based), as the PP scripts clip them."""
        iy = 1 if self.ny0 > 0 else 0
        iz = 1 if self.nz0 > 0 else 0
        return iy, iz

    def is_zero(self):
        return not np.any(self.W)


# --- what each run gives ------------------------------------------------------

def longitudinal(r: Run):
    iy, iz = r.idx()
    return r.W[iz, iy, :]


def quadrupolar(r: Run, plane):
    """PP_TransQuadWake (di = 1): V/pC/m in ECHO's sign."""
    Wy, Wz = r.transverse()
    iy, iz = r.idx()
    if plane == "y":
        h = r.hy / r.unit
        w = (Wy[iz, iy, :] - Wy[iz, iy - 1, :]) / h if iy > 0 else Wy[iz, iy, :] / (h * 0.5)
    else:
        h = r.hz / r.unit
        w = (Wz[iz, iy, :] - Wz[iz - 1, iy, :]) / h if iz > 0 else Wz[iz, iy, :] / (h * 0.5)
    return w * 1e3


def _w_at_beam(r: Run, plane):
    """Transverse wake at the beam: mean of the two mid-points around it
    (0 for a beam on the edge), as PP_TransDipoleWakeY."""
    Wy, Wz = r.transverse()
    iy, iz = r.idx()
    if plane == "y":
        return 0.5 * (Wy[iz, iy, :] + Wy[iz, iy - 1, :]) if iy > 0 else 0 * Wy[iz, 0, :]
    return 0.5 * (Wz[iz, iy, :] + Wz[iz - 1, iy, :]) if iz > 0 else 0 * Wz[0, iy, :]


def dipolar_mirror(r: Run, plane):
    """Symmetric model, beam offset from the electric plane: PP_TransDipoleWakeY
    with mydir0 = '-'. V/pC/m in ECHO's sign."""
    Wy, Wz = r.transverse()
    iy, iz = r.idx()
    if plane == "y":
        w = 0.5 * Wy[iz, iy, :] / ((r.hy / r.unit) * r.ny0)
    else:
        w = 0.5 * Wz[iz, iy, :] / ((r.hz / r.unit) * r.nz0)
    return w * 1e3


def dipolar_difference(r: Run, ref: Run, plane):
    """Full model: (offset run - axis run) / offset, PP_TransDipoleWakeY with
    mydir0 = the axis run. V/pC/m in ECHO's sign."""
    n1, n0, h = ((r.ny0, ref.ny0, r.hy) if plane == "y" else (r.nz0, ref.nz0, r.hz))
    d = (h / r.unit) * (n1 - n0)
    w = (_w_at_beam(r, plane) - _w_at_beam(ref, plane)) / d
    return w * 1e3


# --- case ---------------------------------------------------------------------

def _runs_in(case):
    if os.path.isfile(os.path.join(case, "Results", "wake3Dindirect.bin")):
        return [case]
    return sorted(d for d in glob.glob(os.path.join(case, "*"))
                  if os.path.isfile(os.path.join(d, "Results", "wake3Dindirect.bin")))


def _legacy_dir(case):
    d = os.path.join(case, "wake")
    return d if os.path.isfile(os.path.join(d, "wakez.txt")) else (
        case if os.path.isfile(os.path.join(case, "wakez.txt")) else None)


def is_case(path):
    return bool(_runs_in(path)) or _legacy_dir(path) is not None


def plan(case, axis_run=None):
    """Decide what each run is used for. Returns (roles, notes, runs) with
    roles[kind] = (description, run(s))."""
    runs = [Run(f) for f in _runs_in(case)]
    if not runs:
        raise FileNotFoundError(f"{case}: no run folder with Results/wake3Dindirect.bin")
    notes, roles = [], {}
    live = []
    for r in runs:
        if r.on_electric("y") or r.on_electric("z") or r.is_zero():
            notes.append(f"{r.name}: beam on an electric boundary (no field) - not used")
        else:
            live.append(r)
    # symmetric dipole runs: offset from an electric edge plane
    for plane in ("y", "z"):
        dip = [r for r in live if r.mirror_offset(plane) > 0]
        if len(dip) > 1:
            raise ValueError(f"{case}: several dipolar runs in ECHO {plane}: {[r.name for r in dip]}")
        if dip:
            roles["D" + ECHO_TO_WP[plane]] = ("mirror", dip[0])
    sym_dip = {r.name for _, r in roles.values()}
    rest = [r for r in live if r.name not in sym_dip]
    # axis run
    axis = None
    if axis_run:
        cand = [r for r in rest if r.name == axis_run]
        if not cand:
            raise ValueError(f"{case}: axis run {axis_run} not found among {[r.name for r in rest]}")
        axis = cand[0]
    elif rest:
        mag = [r for r in rest if r.on_magnetic("y") or r.on_magnetic("z")]
        pool = mag or rest
        axis = min(pool, key=lambda r: np.hypot(r.y0, r.z0))
        if not mag and len(rest) > 1:
            notes.append(f"{axis.name}: taken as the axis run (beam closest to y = z = 0); "
                         "use --axis-run to choose another")
    if axis is not None:
        roles["z"] = ("axis", axis)
        roles["Qy"] = ("axis", axis)
        roles["Qx"] = ("axis", axis)
        # full-model dipoles: other runs offset from the axis run in one plane
        for r in rest:
            if r is axis:
                continue
            dy = r.ny0 * r.hy + r.ymin - axis.y0
            dz = r.nz0 * r.hz + r.zmin - axis.z0
            if abs(dy) > 1e-12 and abs(dz) < 1e-12 and "Dy" not in roles:
                roles["Dy"] = ("difference", (r, axis))
            elif abs(dz) > 1e-12 and abs(dy) < 1e-12 and "Dx" not in roles:
                roles["Dx"] = ("difference", (r, axis))
            else:
                notes.append(f"{r.name}: not used (offset from {axis.name} in both or neither plane)")
    return roles, notes, runs


def describe(case, axis_run=None):
    """Lines describing the runs and their use (for the command line)."""
    roles, notes, runs = plan(case, axis_run)
    bc = {0: "magn", 1: "elec", 2: "PML"}
    lines = []
    for r in runs:
        lines.append(f"  {r.name:<12} sigma={r.sigma * 1e3:.4g} mm  beam(ECHO y,z)=({r.y0 * 1e3:.4g},"
                     f"{r.z0 * 1e3:.4g}) mm  BC y0={bc.get(r.bcy[0])} z0={bc.get(r.bcz[0])}")
    for k in KINDS:
        if k in roles:
            how, who = roles[k]
            who = who.name if isinstance(who, Run) else f"{who[0].name} - {who[1].name}"
            lines.append(f"  {k:<3} <- {who} ({how})")
        else:
            lines.append(f"  {k:<3} <- not available")
    lines += ["  note: " + n for n in notes]
    return lines


def _legacy_sigma(case):
    p = _find_input(case)
    if p:
        inp = read_input(p)
        if "BunchSigma" in inp:
            return float(inp["BunchSigma"]) * UNIT.get(str(inp.get("Units", "mm")).strip("'\" "), 1e-3)
    return None


def code_factor(case, kind):
    d = _legacy_dir(case)
    if d is None:
        return None
    p = os.path.join(d, CODE_FILES[kind] + ".txt")
    try:
        return float(open(p).read().split()[0])
    except (OSError, ValueError, IndexError):
        return None


def missing(sigma):
    return make_result(np.array([np.nan, np.nan]), np.array([np.nan, np.nan]), sigma,
                       available=False)


def file_sigma(case):
    """sigma_z [m] written in the case's input files, or None."""
    runs = _runs_in(case)
    if runs:
        sig = {round(Run(r).sigma, 12) for r in runs}
        if len(sig) > 1:
            raise ValueError(f"{case}: runs have different BunchSigma: {sorted(sig)}")
        return sig.pop()
    return _legacy_sigma(case)


def analyse_case(case, sigma=None, axis_run=None):
    """All five components of one ECHO3D case. sigma [m] is read from the input
    files; a given sigma must agree with them (it cannot be changed: ECHO3D
    computes the wake potential of its own bunch)."""
    fs = file_sigma(case)
    if fs is not None and sigma is not None and not np.isclose(fs, sigma, rtol=1e-6):
        raise ValueError(f"{case}: --sigma {sigma * 1e3:.4g} mm differs from the input file "
                         f"({fs * 1e3:.4g} mm); a wake potential cannot be re-evaluated "
                         "for another bunch length")
    sig = fs if fs is not None else sigma
    if sig is None:
        raise ValueError(f"{case}: no input.txt with BunchSigma; give --sigma")

    if not _runs_in(case):                                   # legacy text files
        d = _legacy_dir(case)
        out = {}
        for k in KINDS:
            dat = np.loadtxt(os.path.join(d, f"wake{k}.txt"), ndmin=2)
            out[k] = make_result(dat[:, 0] * 1e-2, SIGN[k] * fill_nan(dat[:, 1]), sig,
                                 code_factor=code_factor(case, k))
        return out

    roles, _notes, _runs = plan(case, axis_run)
    out = {}
    for k in KINDS:
        if k not in roles:
            out[k] = missing(sig)
            continue
        how, who = roles[k]
        if k == "z":
            r = who
            w = longitudinal(r)
        elif k[0] == "Q":
            r = who
            w = quadrupolar(r, "y" if k == "Qy" else "z")
        elif how == "mirror":
            r = who
            w = dipolar_mirror(r, "y" if k == "Dy" else "z")
        else:
            r, ref = who
            w = dipolar_difference(r, ref, "y" if k == "Dy" else "z")
        out[k] = make_result(r.s, SIGN[k] * w, sig, run=r.name, method=how)
    return out
